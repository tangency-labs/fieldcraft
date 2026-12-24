//! Sample SolidCraft designs built in code: test parts whose recipe is this source, so no design
//! file is committed (docs/adr/0001-libraries.md, test geometry).

use solidcore_record::Vec2;
use solidcraft_doc::sketch::{ConstraintKind, Sketch};
use solidcraft_doc::{Direction, Document, Extent, ExtrudeConvention, FeatureKind, Operation, PlaneRef, ProfileSel};

use crate::{Error, Result};

/// The largest dimension a sample design takes.
const MAX_DIMENSION: f64 = 1e6; // unit-factors: a cap on hostile input

/// A rectangular plate with a round through hole, as a parametric design: the sketch's width is
/// driven by the design parameter `width` and the extrusion by `thickness`, so editing either
/// rebuilds the same faces at a new size.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plate {
    /// Along X, mm. At least `depth`.
    pub width: f64,
    /// Along Y, mm.
    pub depth: f64,
    /// Along Z, mm.
    pub thickness: f64,
    /// The hole is centred `depth / 2` from the corner at the origin, so it needs to be smaller
    /// than `depth`.
    pub hole_diameter: f64,
    /// The hole cut as two half discs instead of one circle, so its side is two faces on one
    /// cylinder (a test part for virtual topology, which merges such faces).
    pub hole_halves: bool,
}

impl Default for Plate {
    fn default() -> Self {
        Plate { width: 40.0, depth: 30.0, thickness: 10.0, hole_diameter: 10.0, hole_halves: false }
    }
}

fn failed(e: impl std::fmt::Display) -> Error {
    Error::Failed(format!("sample design: {e}"))
}

fn extrude(sketch: u64, distance: &str, operation: Operation) -> FeatureKind {
    FeatureKind::Extrude {
        sketch: sketch.into(),
        profiles: ProfileSel::All,
        extent: Extent {
            distance: distance.into(),
            // What SolidCraft gives a new extrude; one-sided, so both conventions agree.
            convention: ExtrudeConvention::TotalDistance,
            direction: Direction::Positive,
            distance2: None,
            start_offset: None,
            symmetric_offset: false,
            through_all: false,
            through_all_to_corner: false,
            through_all_by_direction: false,
            second_follows_first: false,
            taper: None,
            taper2: None,
            corner: None,
            to: None,
            to_offset: None,
            from: None,
            through_all2: false,
            to2: None,
            to_offset2: None,
            from_level: false,
            pick_clamped: false,
            from_curved_level: false,
            to_body_apart: false,
            // Picks no object to end at or start from, so no other component's placement.
            picked_placements: Vec::new(),
            one_sided_direction: None,
            to_ref: None,
            from_ref: None,
            to2_ref: None,
            extend_to_face: false,
            to_snapped_face: false,
            to_next: false,
        },
        operation,
        targets: vec![],
        target_features: Vec::new(),
        thin: None,
    }
}

fn sketch_on_xy(doc: &mut Document, sketch: Sketch, name: &str) -> Result<u64> {
    doc.add_feature(FeatureKind::Sketch { plane: PlaneRef::Origin { name: "XY".into() }, sketch }, Some(name)).map_err(failed)
}

/// The plate as `.solidcraft` file bytes.
pub fn plate_design(p: &Plate) -> Result<Vec<u8>> {
    let ok = |v: f64| v.is_finite() && v > 0.0 && v <= MAX_DIMENSION;
    if !(ok(p.width) && ok(p.depth) && ok(p.thickness) && ok(p.hole_diameter)) || p.width < p.depth || p.hole_diameter >= p.depth {
        return Err(Error::Invalid(format!("plate dimensions out of range: {p:?}")));
    }
    let mut doc = Document::new("Plate");
    doc.set_param("width", &format!("{} mm", p.width), Some("mm"), None).map_err(failed)?;
    doc.set_param("thickness", &format!("{} mm", p.thickness), Some("mm"), None).map_err(failed)?;

    let mut sk = Sketch::new();
    let corners = [Vec2::new(0.0, 0.0), Vec2::new(p.width, 0.0), Vec2::new(p.width, p.depth), Vec2::new(0.0, p.depth)];
    let [p0, p1, p2, p3] = corners.map(|c| sk.add_point(c, None));
    let (p0, p1, p2, p3) = (p0.map_err(failed)?, p1.map_err(failed)?, p2.map_err(failed)?, p3.map_err(failed)?);
    let l0 = sk.add_line_pts(p0, p1, None).map_err(failed)?;
    let l1 = sk.add_line_pts(p1, p2, None).map_err(failed)?;
    let l2 = sk.add_line_pts(p2, p3, None).map_err(failed)?;
    let l3 = sk.add_line_pts(p3, p0, None).map_err(failed)?;
    use ConstraintKind::{Coincident, Horizontal, Vertical};
    // Point 0 of a sketch is its origin.
    for c in [Coincident { p: p0, q: 0 }, Horizontal { l: l0 }, Horizontal { l: l2 }, Vertical { l: l1 }, Vertical { l: l3 }] {
        sk.add_constraint(c, None).map_err(failed)?;
    }
    let width = doc.new_model_param("width", "mm").map_err(failed)?;
    sk.add_constraint(ConstraintKind::Length { l: l0, value: p.width }, Some(width)).map_err(failed)?;
    let depth = doc.new_model_param(&format!("{} mm", p.depth), "mm").map_err(failed)?;
    sk.add_constraint(ConstraintKind::Length { l: l1, value: p.depth }, Some(depth)).map_err(failed)?;
    let outline = sketch_on_xy(&mut doc, sk, "Outline")?;
    doc.add_feature(extrude(outline, "thickness", Operation::NewBody), Some("Plate")).map_err(failed)?;

    let (c, r) = (p.depth / 2.0, p.hole_diameter / 2.0);
    // Past the top face, so the cut never ends on it.
    let through = "thickness + 1 mm";
    if p.hole_halves {
        // Each half disc cut on its own: SolidCraft joins arcs of one circle into one face, but
        // the faces of two cuts stay two.
        for (k, (from, to)) in [(Vec2::new(c + r, c), Vec2::new(c - r, c)), (Vec2::new(c - r, c), Vec2::new(c + r, c))].into_iter().enumerate() {
            let mut sk = Sketch::new();
            let centre = sk.add_point(Vec2::new(c, c), None).map_err(failed)?;
            let a = sk.add_point(from, None).map_err(failed)?;
            let b = sk.add_point(to, None).map_err(failed)?;
            sk.add_arc(Vec2::new(c, c), from, to, [Some(centre), Some(a), Some(b)], None).map_err(failed)?;
            sk.add_line_pts(b, a, None).map_err(failed)?;
            let half = sketch_on_xy(&mut doc, sk, &format!("Hole sketch {}", k + 1))?;
            doc.add_feature(extrude(half, through, Operation::Cut), Some(&format!("Hole {}", k + 1))).map_err(failed)?;
        }
    } else {
        let mut sk = Sketch::new();
        sk.add_circle(Vec2::new(c, c), r, None, None).map_err(failed)?;
        let hole = sketch_on_xy(&mut doc, sk, "Hole sketch")?;
        doc.add_feature(extrude(hole, through, Operation::Cut), Some("Hole")).map_err(failed)?;
    }

    solidcraft_io::write_design_container(&doc).map_err(failed)
}

/// [`with_print_face`], the face then lost: its mark names a body the design does not have.
pub fn with_lost_print_face(bytes: &[u8], normal: [f64; 3]) -> Result<Vec<u8>> {
    let mut doc = solidcraft_io::read_design(&with_print_face(bytes, normal)?).map_err(failed)?;
    for target in doc.print_faces.values_mut() {
        target.body = "Gone".into();
        target.name = "Gone".into();
        target.certificate = None;
    }
    solidcraft_io::write_design_container(&doc).map_err(failed)
}

/// The design `bytes` with a print face marked on its first body, as SolidCraft's Print Face does: the flat face whose
/// outward normal is `normal`, a unit vector.
pub fn with_print_face(bytes: &[u8], normal: [f64; 3]) -> Result<Vec<u8>> {
    let mut doc = solidcraft_io::read_design(bytes).map_err(failed)?;
    let mut model = solidcraft_doc::Model::new();
    model.evaluate(&doc);
    let state = model.state();
    let body = state.bodies.first().ok_or_else(|| Error::Invalid("the design has no body".into()))?;
    let faces = solidcraft_doc::naming::face_names(body).len();
    for index in 0..faces {
        // A face that is not flat has no target.
        let Ok(target) = doc.print_face_target(body, index) else { continue };
        doc.print_faces.insert(body.name.clone(), target);
        let Some(Ok(face)) = doc.print_face(&state, body) else { continue };
        let along = face.normal.x * normal[0] + face.normal.y * normal[1] + face.normal.z * normal[2];
        if along > 1.0 - crate::design::GRID {
            return solidcraft_io::write_design_container(&doc).map_err(failed);
        }
    }
    Err(Error::Invalid(format!("no flat face points along {normal:?}")))
}

/// A 2 × 3 × 4 mm IGES solid named Pad.
pub fn iges_block() -> Result<Vec<u8>> {
    let shape = crate::block([0.0; 3], [2.0, 3.0, 4.0])?;
    let text = solidcraft_kernel::guard("write sample IGES", || {
        solidcraft_kernel::iges_export_bodies(
            &[solidcraft_kernel::ExportBody { name: "Pad".into(), body: &shape.body, color: None }],
            &solidcraft_kernel::StepHeader::default(),
        )
    })?;
    Ok(text.into_bytes())
}

/// A STEP assembly with two occurrences of the same 2 × 3 × 4 mm block.
/// The second component is translated along X by `offset` millimetres.
pub fn step_assembly(offset: f64) -> Result<Vec<u8>> {
    use solidcraft_kernel::{ExportBody, ExportProduct, StepHeader, guard, step_export_products};
    if !offset.is_finite() || offset.abs() > MAX_DIMENSION {
        return Err(Error::Invalid(format!("sample occurrence offset out of range: {offset}")));
    }
    let shape = crate::block([0.0; 3], [2.0, 3.0, 4.0])?;
    let placement = |x| [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [x, 0.0, 0.0, 1.0]];
    let pair = ExportProduct {
        part_number: String::new(),
        revision: String::new(),
        name: "Pair".into(),
        bodies: vec![],
        children: vec![(1, placement(0.0), "Left".into()), (1, placement(offset), "Right".into())],
    };
    let pad = ExportProduct {
        part_number: String::new(),
        revision: String::new(),
        name: "Pad".into(),
        bodies: vec![ExportBody { name: "Insert".into(), body: &shape.body, color: None }],
        children: vec![],
    };
    let text = guard("write sample STEP assembly", || step_export_products(&[pair, pad], 0, &StepHeader::default()))?;
    Ok(text.into_bytes())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hostile_dimensions_are_an_error() {
        let base = Plate::default();
        for p in [
            Plate { width: f64::NAN, ..base },
            Plate { width: -1.0, ..base },
            Plate { thickness: 0.0, ..base },
            Plate { thickness: f64::INFINITY, ..base },
            Plate { width: 10.0, ..base },
            Plate { hole_diameter: 30.0, ..base },
            Plate { depth: 1e300, width: 1e300, ..base },
        ] {
            assert!(plate_design(&p).is_err(), "{p:?}");
        }
    }
}
