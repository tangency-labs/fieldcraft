//! The curves of a DXF drawing, as those of a sketch ([`SketchCurves`]).
//!
//! SolidCraft reads the file (`solidcraft_io`: lines, arcs, circles, ellipses, polylines with bulges, splines, blocks
//! expanded, ASCII or binary, scaled to millimetres by the file's `$INSUNITS`; millimetres when it names no unit). Its
//! shapes are put into a SolidCraft sketch on the XY plane, whose curves are read as a drawn sketch's are, so an ellipse
//! or a spline is the same exact curve here as there. Each shape keeps its own ends: nothing is moved to join them.
//! What is no curve (text, dimensions, hatches, points) is left out and named.

use std::collections::BTreeMap;

use solidcore_record::Plane;
use solidcraft_doc::sketch::{CurveKind, Nurbs, Sketch, SketchError};
use solidcraft_io::Geom2;
use solidcraft_kernel::{KernelError, guard};

use crate::curves::{Skipped, curves_of};
use crate::{Error, Result, SketchCurves};

/// The largest DXF file read, in bytes: SolidCraft's own limit for a drawing.
pub const MAX_DXF_BYTES: u64 = solidcraft_io::MAX_DRAWING_BYTES as u64;
/// Most curves taken from one drawing: a section's outline has a few hundred, a floor plan many thousands.
pub const MAX_DXF_CURVES: usize = 5000;

/// The curves of the DXF file `bytes`, named `name` in messages.
pub fn dxf_curves(name: &str, bytes: &[u8]) -> Result<SketchCurves> {
    if bytes.len() as u64 > MAX_DXF_BYTES {
        return Err(Error::Invalid(format!("drawing `{name}` is larger than {} MB", MAX_DXF_BYTES >> 20)));
    }
    guard("read DXF", || {
        let refuse = |e: solidcraft_io::IoError| KernelError::Invalid(format!("drawing `{name}`: {e}"));
        let text = solidcraft_io::dxf_text_from_bytes(bytes).map_err(refuse)?;
        let (shapes, left_out) = solidcraft_io::read_dxf_counting(&text).map_err(refuse)?;
        let mut others: BTreeMap<String, usize> = left_out.into_iter().collect();
        if shapes.len() > MAX_DXF_CURVES {
            return Err(KernelError::Invalid(format!(
                "drawing `{name}` has {} curves; at most {MAX_DXF_CURVES} are read: save the section alone",
                shapes.len()
            )));
        }
        let mut sketch = Sketch::new();
        let mut refused = Vec::new();
        for shape in &shapes {
            let (kind, added) = add(&mut sketch, shape);
            match added {
                Ok(true) => {}
                Ok(false) => *others.entry(kind.into()).or_default() += 1,
                Err(e) => refused.push(Skipped { curve: kind.into(), why: e.to_string() }),
            }
        }
        let mut out = curves_of(0, name, &sketch, &Plane::XY);
        out.skipped.extend(refused);
        out.skipped
            .extend(others.into_iter().map(|(kind, n)| Skipped { curve: kind, why: format!("{n} in the drawing: not a curve of an outline") }));
        Ok(out)
    })
    .map_err(Error::from)
}

/// `shape` added to `sketch`: its DXF type, and whether it is a curve.
fn add(sketch: &mut Sketch, shape: &Geom2) -> (&'static str, std::result::Result<bool, SketchError>) {
    match shape {
        Geom2::Point(_) => ("POINT", Ok(false)),
        Geom2::Text { .. } => ("TEXT", Ok(false)),
        // A line of no length joins what is on either side of it: nothing to draw.
        Geom2::Line(a, b) if a == b => ("LINE", Ok(true)),
        Geom2::Line(a, b) => ("LINE", sketch.add_line(*a, *b, None, None, None).map(|_| true)),
        Geom2::Circle(c, r) => ("CIRCLE", sketch.add_circle(*c, *r, None, None).map(|_| true)),
        Geom2::Arc { c, a, b } => ("ARC", sketch.add_arc(*c, *a, *b, [None; 3], None).map(|_| true)),
        Geom2::Ellipse { c, major, minor } => ("ELLIPSE", curve(sketch, &[*c, *major], |at| CurveKind::Ellipse { c: at[0], m: at[1], r: *minor })),
        Geom2::Spline { pts, control, degree } => {
            let spline = |at: &[usize]| CurveKind::Spline {
                pts: at.to_vec(),
                control: *control,
                degree: *degree,
                periodic: false,
                nurbs: None,
                handles: Vec::new(),
            };
            ("SPLINE", curve(sketch, pts, spline))
        }
        Geom2::Nurbs { pts, degree, knots, weights } => {
            let spline = |at: &[usize]| CurveKind::Spline {
                pts: at.to_vec(),
                control: true,
                degree: *degree,
                periodic: false,
                nurbs: Some(Nurbs { knots: knots.clone(), weights: weights.clone() }),
                handles: Vec::new(),
            };
            ("SPLINE", curve(sketch, pts, spline))
        }
        Geom2::Conic { a, apex, b, rho } => {
            ("ELLIPSE", curve(sketch, &[*a, *b, *apex], |at| CurveKind::Conic { a: at[0], b: at[1], apex: at[2], rho: *rho }))
        }
    }
}

/// The curve `kind` makes of `points`, each a point of its own; `kind` is given as many indices as there are points.
fn curve(sketch: &mut Sketch, points: &[solidcore_record::Vec2], kind: impl Fn(&[usize]) -> CurveKind) -> std::result::Result<bool, SketchError> {
    let at = points.iter().map(|p| sketch.add_point(*p, None)).collect::<std::result::Result<Vec<_>, _>>()?;
    sketch.add_curve(kind(&at), None).map(|_| true)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An ASCII DXF of these entities (group code and value pairs), its `$INSUNITS` `units`.
    fn file(units: u32, entities: &[&[(i32, &str)]]) -> Vec<u8> {
        let units = units.to_string();
        let mut pairs = vec![(0, "SECTION"), (2, "HEADER"), (9, "$INSUNITS"), (70, units.as_str()), (0, "ENDSEC"), (0, "SECTION"), (2, "ENTITIES")];
        pairs.extend(entities.iter().flat_map(|e| e.iter().copied()));
        pairs.extend([(0, "ENDSEC"), (0, "EOF")]);
        pairs.iter().map(|(code, value)| format!("{code}\n{value}\n")).collect::<String>().into_bytes()
    }

    #[test]
    fn lines_arcs_and_circles_come_in_in_millimetres() {
        // In inches: a line, a quarter circle and a circle; a text is left out.
        let drawing = file(
            1,
            &[
                &[(0, "LINE"), (8, "0"), (10, "0"), (20, "0"), (11, "2"), (21, "0")],
                &[(0, "ARC"), (8, "0"), (10, "2"), (20, "1"), (40, "1"), (50, "270"), (51, "0")],
                &[(0, "CIRCLE"), (8, "0"), (10, "1"), (20, "1"), (40, "0.25")],
                &[(0, "TEXT"), (8, "0"), (10, "0"), (20, "0"), (40, "1"), (1, "rail")],
            ],
        );
        let c = dxf_curves("rail.dxf", &drawing).unwrap();
        assert_eq!(c.name, "rail.dxf");
        let lengths: Vec<f64> = c.curves.iter().map(|c| c.length).collect();
        let want = [50.8, 25.4 * std::f64::consts::FRAC_PI_2, 12.7 * std::f64::consts::PI];
        assert!(lengths.len() == 3 && lengths.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9 * b), "{lengths:?}");
        assert!(c.curves.iter().all(|c| c.exact && !c.three_d) && c.curves[2].closed && !c.curves[1].closed, "{c:?}");
        let end = c.curves[0].points(1).unwrap()[1];
        assert!((end[0] - 50.8).abs() < 1e-9 && end[1].abs() < 1e-9 && end[2] == 0.0, "{end:?}");
        assert!(c.skipped.iter().any(|s| s.curve == "TEXT"), "{:?}", c.skipped);
    }

    #[test]
    fn a_polyline_with_a_bulge_and_an_ellipse_keep_their_curves() {
        let drawing = file(
            4,
            &[
                // A 10 × 20 bar whose top is a half circle: a bulge of 1 is half a turn.
                &[
                    (0, "LWPOLYLINE"),
                    (8, "0"),
                    (90, "4"),
                    (70, "1"),
                    (10, "0"),
                    (20, "0"),
                    (10, "10"),
                    (20, "0"),
                    (10, "10"),
                    (20, "20"),
                    (42, "1"),
                    (10, "0"),
                    (20, "20"),
                ],
                &[(0, "ELLIPSE"), (8, "0"), (10, "50"), (20, "0"), (11, "10"), (21, "0"), (40, "0.5"), (41, "0"), (42, "6.283185307179586")],
            ],
        );
        let c = dxf_curves("bar.dxf", &drawing).unwrap();
        let total: f64 = c.curves.iter().map(|c| c.length).sum();
        // An ellipse of half axes 10 and 5 is 48.442241102738 long (4 a E(e), e² = 3/4).
        let want = 10.0 + 20.0 + 20.0 + 5.0 * std::f64::consts::PI + 48.442_241_102_738;
        assert!((total - want).abs() < 1e-6 * want, "{total} {want}: {:?}", c.skipped);
        assert!(c.curves.iter().any(|c| c.closed), "the ellipse is whole");
    }

    /// No file is a panic: what is no drawing is refused by its name.
    #[test]
    fn hostile_drawings_are_refused_by_name() {
        let line: &[(i32, &str)] = &[(0, "LINE"), (10, "0"), (20, "0"), (11, "1"), (21, "0")];
        let many = vec![line; MAX_DXF_CURVES + 1];
        for bytes in [b"".to_vec(), b"not a drawing".to_vec(), vec![0xff; 64], b"AutoCAD Binary DXF\r\n\x1a\0\x01".to_vec(), file(4, &many)] {
            let e = dxf_curves("bad.dxf", &bytes).map(|c| c.curves.len());
            assert!(matches!(&e, Ok(0)) || e.as_ref().is_err_and(|e| e.to_string().contains("bad.dxf")), "{e:?}");
        }
        assert!(dxf_curves("many.dxf", &file(4, &many)).unwrap_err().to_string().contains("save the section alone"));
        // Numbers out of any range, and an arc and a circle of no radius.
        for entity in [
            &[(0, "LINE"), (10, "1e308"), (20, "nan"), (11, "-1e308"), (21, "inf")][..],
            &[(0, "ARC"), (10, "0"), (20, "0"), (40, "0"), (50, "0"), (51, "90")][..],
            &[(0, "CIRCLE"), (10, "0"), (20, "0"), (40, "-1")][..],
        ] {
            if let Ok(c) = dxf_curves("odd.dxf", &file(4, &[entity])) {
                assert!(c.curves.iter().all(|c| c.length.is_finite() && c.points(4).is_ok()), "{c:?}");
            }
        }
    }
}
