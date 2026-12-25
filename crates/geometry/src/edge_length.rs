//! The length of a body's edges along their exact curves (#1524).
//!
//! An edge's polyline ([`crate::Edge::points`]) is a chord of its curve: shorter than the curve
//! by an amount the tessellation tolerance sets, not the geometry. Here each edge is measured on
//! the B-rep record's curve instead, by the kernel's exact arc length
//! (`solidcraft_kernel::curves::arc_length`) over the stretch of the curve's parameter the edge
//! covers.
//!
//! A listed edge is a B-rep edge, several joined end to end (the pieces of an edge a merge of
//! faces left, [`crate::virtual_faces`]), or a piece of one (a face split along a plane,
//! [`crate::face_split`]). Each stretch of its polyline is matched to the B-rep edge whose
//! polyline it copies, segment by segment (the merges and cuts copy the B-rep's points, and the
//! analysis tessellation shares its edges' end points between them). A whole B-rep edge is
//! measured over its parameter interval; a piece ends at a point of the polyline that is not one
//! of the B-rep edge's own points (where the plane crossed a chord), whose parameter is that of
//! the nearest point of the curve (`solidcraft_kernel::curves::closest_point`). A stretch the
//! kernel does not measure, or a segment matched to no B-rep edge, keeps its polyline's length,
//! and the edge says its length is not exact.

use std::collections::BTreeMap;

use solidcore_record::brep::{Brep, Curve};
use solidcraft_kernel::{KernelError, curves, guard};

use crate::edges::{distance, polyline_length};

/// Relative rounding of a sum of doubles over an edge: the floor under the distance a cut point
/// may lie off the chord it was computed on.
const ROUNDING: f64 = 1e-13;

/// The exact lengths of `edges` (polylines of the listed edges, built from `brep`'s), by edge;
/// with each, whether all of it was measured on the curve. `brep` are the B-rep's own edge
/// polylines (its tessellation before merges and cuts): its edge `e` is `record`'s edge `e`.
pub(crate) fn lengths(record: &Brep, brep: &[Vec<[f64; 3]>], edges: &[Vec<[f64; 3]>]) -> Vec<(f64, bool)> {
    let curves = Curves::new(record, brep);
    edges.iter().map(|line| curves.length(line)).collect()
}

/// A point's exact coordinates, to find a polyline's points among the B-rep's.
fn key(p: [f64; 3]) -> [u64; 3] {
    p.map(f64::to_bits)
}

/// `f`, a kernel call, under the kernel's guard (a panic is an error): its answer, or `None`.
fn guarded<T>(call: &'static str, f: impl FnOnce() -> Option<T>) -> Option<T> {
    guard(call, || Ok::<_, KernelError>(f())).ok().flatten()
}

/// Where a point of a listed edge's polyline lies on a B-rep edge's polyline: its own point
/// `index`, or on its segment `index`..`index + 1` (a cut point).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Place {
    Point(usize),
    OnSegment(usize),
}

impl Place {
    /// Its position along the polyline, in points.
    fn along(self) -> f64 {
        match self {
            Place::Point(i) => i as f64,
            Place::OnSegment(i) => i as f64 + 0.5,
        }
    }
}

/// A stretch of a listed edge's polyline on one B-rep edge, from `start` to `end` along it.
#[derive(Debug, Clone, Copy)]
struct Stretch {
    edge: usize,
    start: ([f64; 3], Place),
    end: ([f64; 3], Place),
    /// Its polyline's length, kept where the curve does not answer.
    chord: f64,
}

/// A piece of a listed edge's polyline: a stretch on a B-rep edge, or a segment on none (its
/// chord).
enum Piece {
    On(Stretch),
    Off(f64),
}

struct Curves<'a> {
    record: &'a Brep,
    /// The kernel's linear tolerance (mm).
    tolerance: f64,
    brep: &'a [Vec<[f64; 3]>],
    /// Each B-rep polyline point's places: (edge, index).
    points: BTreeMap<[u64; 3], Vec<(usize, usize)>>,
}

impl<'a> Curves<'a> {
    fn new(record: &'a Brep, brep: &'a [Vec<[f64; 3]>]) -> Self {
        let mut points: BTreeMap<[u64; 3], Vec<(usize, usize)>> = BTreeMap::new();
        for (e, line) in brep.iter().enumerate() {
            for (i, p) in line.iter().enumerate() {
                points.entry(key(*p)).or_default().push((e, i));
            }
        }
        let tolerance =
            if record.tolerance.is_finite() && record.tolerance > 0.0 { record.tolerance } else { fieldcraft_model::units::min_geometry_length() };
        Curves { record, tolerance, brep, points }
    }

    /// The listed edge `line`'s length and whether all of it was measured on a curve.
    fn length(&self, line: &[[f64; 3]]) -> (f64, bool) {
        let mut total = 0.0;
        let mut exact = line.len() > 1;
        for piece in self.pieces(line) {
            let (l, on_curve) = match piece {
                Piece::On(s) => self.arc(&s).map_or((s.chord, false), |l| (l, true)),
                Piece::Off(chord) => (chord, false),
            };
            total += l;
            exact &= on_curve;
        }
        (total, exact)
    }

    /// `line` cut into stretches on one B-rep edge each, in order.
    fn pieces(&self, line: &[[f64; 3]]) -> Vec<Piece> {
        let mut out: Vec<Piece> = Vec::new();
        for w in line.windows(2) {
            let (a, b) = (w[0], w[1]);
            let chord = distance(a, b);
            let Some((e, pa, pb)) = self.segment(a, b) else {
                out.push(Piece::Off(chord));
                continue;
            };
            // A stretch carries on where the last one ended on the same edge, the same way.
            if let Some(Piece::On(last)) = out.last_mut()
                && last.edge == e
                && last.end.1 == pa
                && (pa.along() - last.start.1.along()) * (pb.along() - pa.along()) > 0.0
            {
                last.end = (b, pb);
                last.chord += chord;
                continue;
            }
            out.push(Piece::On(Stretch { edge: e, start: (a, pa), end: (b, pb), chord }));
        }
        out
    }

    /// The B-rep edge and places of segment `a`–`b`: both points the edge's own and next to each
    /// other on it, or one of them its own and the other on a segment beside it (a cut point).
    fn segment(&self, a: [f64; 3], b: [f64; 3]) -> Option<(usize, Place, Place)> {
        let at = |p: [f64; 3]| self.points.get(&key(p)).map(Vec::as_slice).unwrap_or(&[]);
        let (pa, pb) = (at(a), at(b));
        for &(e, i) in pa {
            if let Some(&(_, j)) = pb.iter().find(|&&(f, j)| f == e && i.abs_diff(j) == 1) {
                return Some((e, Place::Point(i), Place::Point(j)));
            }
        }
        // One end a cut point: on a segment beside the other end, of the other end's edge.
        let beside = |known: &[(usize, usize)], cut: [f64; 3]| {
            known.iter().find_map(|&(e, i)| {
                let line = self.brep.get(e)?;
                let near = |s: usize| Some((s, segment_distance(*line.get(s)?, *line.get(s + 1)?, cut)));
                let (s, d) = [i.checked_sub(1).and_then(near), near(i)].into_iter().flatten().min_by(|x, y| x.1.total_cmp(&y.1))?;
                (d <= self.on_chord(line)).then_some((e, i, s))
            })
        };
        if pb.is_empty()
            && let Some((e, i, s)) = beside(pa, b)
        {
            return Some((e, Place::Point(i), Place::OnSegment(s)));
        }
        if pa.is_empty()
            && let Some((e, j, s)) = beside(pb, a)
        {
            return Some((e, Place::OnSegment(s), Place::Point(j)));
        }
        // Both ends cut points (two cuts across one chord): the B-rep segment both lie on.
        if pa.is_empty() && pb.is_empty() {
            for (e, line) in self.brep.iter().enumerate() {
                let near = self.on_chord(line);
                for (s, w) in line.windows(2).enumerate() {
                    if segment_distance(w[0], w[1], a) <= near && segment_distance(w[0], w[1], b) <= near {
                        return Some((e, Place::OnSegment(s), Place::OnSegment(s)));
                    }
                }
            }
        }
        None
    }

    /// How far off a B-rep polyline's chord a cut point may lie and still be on it: the kernel's
    /// tolerance (a cut point is computed on the chord, so it lies on it to rounding).
    fn on_chord(&self, line: &[[f64; 3]]) -> f64 {
        self.tolerance.max(polyline_length(line) * ROUNDING)
    }

    /// Stretch `s`'s length along its curve; `None` where the kernel does not measure it.
    fn arc(&self, s: &Stretch) -> Option<f64> {
        let edge = self.record.edges.get(s.edge)?;
        let line = self.brep.get(s.edge)?;
        let last = line.len().checked_sub(1).filter(|&l| l > 0)?;
        let [t0, t1] = guarded("edge interval", || curves::edge_curve_interval(edge))?;
        let curve = &edge.curve;
        let closed = distance(self.point(curve, t0)?, self.point(curve, t1)?) <= self.tolerance;
        let invert = |p: [f64; 3]| self.parameter(curve, p, [t0, t1], closed);
        // The polyline runs from the interval's start to its end, or the other way: for a
        // closed edge, its second point is nearer the start.
        let forward = if closed {
            let t = invert(*line.get(1)?)?;
            (t - t0).abs() < (t1 - t).abs()
        } else {
            let first = *line.first()?;
            distance(first, self.point(curve, t0)?) <= distance(first, self.point(curve, t1)?)
        };
        let (lo, hi) = if forward { (t0, t1) } else { (t1, t0) };
        let param = |(p, place): ([f64; 3], Place)| match place {
            Place::Point(0) => Some(lo),
            Place::Point(i) if i == last => Some(hi),
            Place::Point(_) | Place::OnSegment(_) => invert(p),
        };
        let (a, b) = (param(s.start)?, param(s.end)?);
        let length = guarded("arc length", || curves::arc_length(curve, Some([a.min(b), a.max(b)])).ok())?;
        length.is_finite().then_some(length)
    }

    fn point(&self, curve: &Curve, t: f64) -> Option<[f64; 3]> {
        let p = guarded("curve point", || curves::curve_point(curve, t))?;
        Some([p.x, p.y, p.z]).filter(|p| p.iter().all(|x| x.is_finite()))
    }

    /// The parameter of the point of `curve` nearest `p`, within the edge's `interval`. The
    /// kernel searches a periodic curve over one period of its own, so its answer may be a
    /// period away from the edge's stretch: a closed edge's interval is a period; a circle's or
    /// an ellipse's period is a full turn, tried either way and kept where the curve is at the
    /// same point.
    fn parameter(&self, curve: &Curve, p: [f64; 3], [t0, t1]: [f64; 2], closed: bool) -> Option<f64> {
        let found = guarded("closest point on a curve", || curves::closest_point(curve, p, self.tolerance).ok().flatten())?;
        let t = found.parameter;
        if !t.is_finite() {
            return None;
        }
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        let inside = |t: f64| t >= lo - self.tolerance && t <= hi + self.tolerance;
        let period = hi - lo;
        if closed && period > 0.0 {
            return Some((lo + (t - lo).rem_euclid(period)).clamp(lo, hi));
        }
        if inside(t) {
            return Some(t.clamp(lo, hi));
        }
        if !matches!(curve, Curve::Circle { .. } | Curve::Ellipse { .. }) {
            return None;
        }
        let at = self.point(curve, t)?;
        let turn = std::f64::consts::TAU;
        [t + turn, t - turn, t + 2.0 * turn, t - 2.0 * turn]
            .into_iter()
            .filter(|&u| inside(u))
            .find(|&u| self.point(curve, u).is_some_and(|q| distance(q, at) <= self.tolerance))
            .map(|u| u.clamp(lo, hi))
    }
}

/// The distance from `p` to the segment `a`–`b`.
fn segment_distance(a: [f64; 3], b: [f64; 3], p: [f64; 3]) -> f64 {
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ap = [p[0] - a[0], p[1] - a[1], p[2] - a[2]];
    let len2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
    let t = if len2 > 0.0 { ((ap[0] * ab[0] + ap[1] * ab[1] + ap[2] * ab[2]) / len2).clamp(0.0, 1.0) } else { 0.0 };
    distance([a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2]], p)
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use crate::face_split::FaceSplit;
    use crate::sample::{self, Plate};
    use crate::virtual_faces::Merge;
    use crate::{Design, FaceSurface, open_design, open_geometry};

    /// The plate (40 × 30 × 10 mm, a Ø10 through hole at (15, 15)), its hole in two halves if
    /// `halves`.
    fn plate(halves: bool) -> Design {
        open_design(&sample::plate_design(&Plate { hole_halves: halves, ..Plate::default() }).unwrap()).unwrap()
    }

    /// The edges of the open design's first body that bound a cylindrical face and lie in the
    /// plane z = `z`: the hole's rim pieces there.
    fn rims(d: &Design, z: f64) -> Vec<crate::Edge> {
        let b = &d.bodies[0];
        let s = b.face_surfaces().unwrap();
        b.edges()
            .unwrap()
            .into_iter()
            .filter(|e| e.faces.iter().any(|&f| matches!(s[f as usize], Some(FaceSurface::Cylinder { .. }))))
            .filter(|e| e.points.iter().all(|p| (p[2] - z).abs() < 1e-9))
            .collect()
    }

    fn polyline(e: &crate::Edge) -> f64 {
        super::polyline_length(&e.points)
    }

    /// The hole's rim circles are π·10 mm long to the kernel's tolerance, where their polylines
    /// are shorter; the straight edges keep their lengths.
    #[test]
    fn a_circle_is_measured_on_the_circle() {
        let d = plate(false);
        for z in [0.0, 10.0] {
            let rim = rims(&d, z);
            assert_eq!(rim.len(), 1, "{rim:?}");
            let r = &rim[0];
            assert!(r.length_exact, "{}", r.name);
            assert!((r.length - 10.0 * PI).abs() < 1e-6, "{}: {}", r.name, r.length);
            assert!(polyline(r) < r.length - 1e-6, "the polyline {} is a chord of the circle", polyline(r));
        }
        for e in d.bodies[0].edges().unwrap() {
            assert!(e.length_exact, "{}", e.name);
            if e.points.len() == 2 {
                assert!((e.length - polyline(&e)).abs() < 1e-9, "{}: {} against {}", e.name, e.length, polyline(&e));
            }
        }
    }

    /// Merging the hole's two halves joins each rim's two half circles into one edge: measured on
    /// both arcs, π·10 mm.
    #[test]
    fn joined_arcs_are_measured_on_each() {
        let d = plate(true);
        let b = &d.bodies[0];
        let s = b.face_surfaces().unwrap();
        let halves: Vec<String> =
            b.faces().iter().zip(s).filter(|(_, s)| matches!(s, Some(FaceSurface::Cylinder { .. }))).map(|(f, _)| f.name.clone()).collect();
        assert_eq!(halves.len(), 2);
        for z in [0.0, 10.0] {
            let rim = rims(&d, z);
            assert_eq!(rim.len(), 2, "two half circles: {rim:?}");
            for r in &rim {
                assert!(r.length_exact && (r.length - 5.0 * PI).abs() < 1e-6, "{}: {}", r.name, r.length);
            }
        }
        let body = b.name.clone();
        let d = d.merged(&[Merge { name: "Hole".into(), body, faces: halves, into: None }]).unwrap();
        assert!(d.errors.is_empty(), "{:?}", d.errors);
        for z in [0.0, 10.0] {
            let rim = rims(&d, z);
            assert_eq!(rim.len(), 1, "one circle: {rim:?}");
            assert!(rim[0].length_exact && (rim[0].length - 10.0 * PI).abs() < 1e-6, "{}: {}", rim[0].name, rim[0].length);
        }
    }

    /// Splitting the top through the hole's axis cuts the top rim into two half circles, each
    /// measured on the circle from the cut points: π·5 mm.
    #[test]
    fn pieces_of_a_cut_edge_are_measured_from_the_cut() {
        let d = plate(false);
        let b = &d.bodies[0];
        let s = b.face_surfaces().unwrap();
        let top = b
            .faces()
            .iter()
            .zip(&s)
            .find(|(_, s)| matches!(s, Some(FaceSurface::Plane { normal, point }) if normal[2] > 0.5 && point[2] > 9.0))
            .unwrap()
            .0
            .name
            .clone();
        let (body, sag) = (b.name.clone(), b.size().unwrap() * crate::EDGE_TOLERANCE);
        // Off the axis too: x = 13 cuts the circle where its chord is not a diameter.
        for (x, expected) in [(15.0, [5.0 * PI, 5.0 * PI]), (13.0, [2.0 * (0.4f64).acos() * 5.0, 2.0 * PI * 5.0 - 2.0 * (0.4f64).acos() * 5.0])] {
            let split = FaceSplit { name: "S".into(), body: body.clone(), face: top.clone(), point: [x, 0.0, 0.0], normal: [1.0, 0.0, 0.0] };
            let cut = plate(false).split(&[split]).unwrap();
            assert!(cut.errors.is_empty(), "{:?}", cut.errors);
            let rim = rims(&cut, 10.0);
            // The rim in pieces (the circle's own start at x = 20 is one more end): summed on
            // each side of the cut.
            let faces = cut.bodies[0].faces();
            let side = |name: &str| -> f64 {
                rim.iter()
                    .filter(|r| r.faces.iter().any(|&f| faces[f as usize].name == name))
                    .inspect(|r| assert!(r.length_exact, "{}", r.name))
                    .map(|r| r.length)
                    .sum()
            };
            let (a, b) = (side("split:S:a"), side("split:S:b"));
            // The cut points lie on a chord, up to the tessellation's sag off the circle: their
            // nearest points on the circle are within that of the plane's crossing.
            let [want_a, want_b] = expected;
            assert!((a - want_b).abs() < sag || (a - want_a).abs() < sag, "{a} against {expected:?}");
            assert!((a + b - 10.0 * PI).abs() < 1e-6, "{a} + {b}");
        }
    }

    /// Two splits of the top close enough to cross the rim between the same two of its polyline's
    /// points: the piece between them has two cut ends, and is measured on the circle too.
    #[test]
    fn a_piece_between_two_cuts_is_measured_on_the_curve() {
        let d = plate(false);
        let b = &d.bodies[0];
        let s = b.face_surfaces().unwrap();
        let top = b
            .faces()
            .iter()
            .zip(&s)
            .find(|(_, s)| matches!(s, Some(FaceSurface::Plane { normal, point }) if normal[2] > 0.5 && point[2] > 9.0))
            .unwrap()
            .0
            .name
            .clone();
        // A rim point's neighbours on the polyline: cut just either side of the topmost point.
        let rim = rims(&d, 10.0).remove(0);
        let (k, apex) = rim.points.iter().enumerate().max_by(|x, y| x.1[1].total_cmp(&y.1[1])).unwrap();
        let next = rim.points[k + 1];
        let (x1, x2) = (apex[0] + 0.25 * (next[0] - apex[0]), apex[0] + 0.75 * (next[0] - apex[0]));
        let (x1, x2) = (x1.min(x2), x1.max(x2));
        let split = |name: &str, face: &str, x: f64| FaceSplit {
            name: name.into(),
            body: b.name.clone(),
            face: face.into(),
            point: [x, 0.0, 0.0],
            normal: [1.0, 0.0, 0.0],
        };
        // The second cut splits the side of the first past x1.
        let cut = plate(false).split(&[split("S", &top, x1), split("T", "split:S:b", x2)]).unwrap();
        assert!(cut.errors.is_empty(), "{:?}", cut.errors);
        let pieces = rims(&cut, 10.0);
        assert!(pieces.len() >= 3, "{pieces:?}");
        for p in &pieces {
            assert!(p.length_exact, "{}: {:?}", p.name, p.points);
        }
        let whole: f64 = pieces.iter().map(|p| p.length).sum();
        assert!((whole - 10.0 * PI).abs() < 1e-6, "{whole}");
    }

    /// An open elliptic arc across the curve's start (interval [5.5, 7.0]): a point on it at
    /// t = 6.5 is found at 6.5, not at the kernel's equivalent 6.5 − 2π outside the arc.
    #[test]
    fn a_point_of_an_arc_across_the_start_is_found_on_the_arc() {
        use solidcore_record::brep::{Curve, Frame};
        let d = plate(false);
        let curves = super::Curves::new(d.bodies[0].body.record(), &[]);
        let curve = Curve::Ellipse { frame: Frame { origin: [0.0; 3], x_axis: [1.0, 0.0, 0.0], y_axis: [0.0, 1.0, 0.0] }, radii: [30.0, 15.0] };
        let p = [30.0 * 6.5f64.cos(), 15.0 * 6.5f64.sin(), 0.0];
        let t = curves.parameter(&curve, p, [5.5, 7.0], false).unwrap();
        assert!((t - 6.5).abs() < 1e-6, "{t}");
    }

    /// The perimeter of an ellipse of semi-axes `a` and `b` by the Gauss–Kummer series
    /// `π(a + b) Σ C(1/2, n)² hⁿ`, `h = ((a − b)/(a + b))²` (Abramowitz and Stegun 17.3.12 in
    /// another form; it converges geometrically in h).
    fn ellipse_perimeter(a: f64, b: f64) -> f64 {
        let h = ((a - b) / (a + b)).powi(2);
        let (mut sum, mut c, mut hn) = (1.0, 1.0, 1.0);
        for n in 1..200 {
            // C(1/2, n) = C(1/2, n − 1)·(1/2 − n + 1)/n.
            c *= (0.5 - (n - 1) as f64) / n as f64;
            hn *= h;
            sum += c * c * hn;
        }
        PI * (a + b) * sum
    }

    /// #1524: the elliptic edges of an elliptic cylinder (semi-axes 30 × 15 mm) are as long as
    /// the ellipse, 145.3267 mm, not the 145.27 mm of their polylines.
    #[test]
    fn an_ellipse_is_measured_on_the_ellipse() {
        let (a, b) = (30.0, 15.0);
        let text = extruded_section_step(&format!("#14=ELLIPSE('',#13,{a:?},{b:?});\n#22=ELLIPSE('',#21,{a:?},{b:?});"), [a, 0.0], 20.0);
        let (d, _) = open_geometry("elliptic-cylinder.step", text.as_bytes()).unwrap();
        let exact = ellipse_perimeter(a, b);
        assert!((exact - 145.3267).abs() < 1e-4, "{exact}");
        let edges = d.bodies[0].edges().unwrap();
        let flat = |e: &&crate::Edge| e.points.iter().all(|p| (p[2] - e.points[0][2]).abs() < 1e-9);
        let ellipses: Vec<_> = edges.iter().filter(flat).collect();
        assert_eq!(ellipses.len(), 2, "{edges:?}");
        for e in ellipses {
            assert!(e.length_exact, "{}", e.name);
            assert!((e.length - exact).abs() < 1e-6, "{}: {} against {exact}", e.name, e.length);
            assert!(polyline(e) < exact - 1e-3, "the polyline {} is shorter", polyline(e));
        }
        let side = edges.iter().find(|e| !flat(e)).unwrap();
        assert!(side.length_exact && (side.length - 20.0).abs() < 1e-9, "{}: {}", side.name, side.length);
    }

    /// A cylinder of height `h` (mm) written by hand as STEP: two planes and a linear extrusion
    /// of a closed section curve. `curves` defines the section at the bottom as entity #14 and at
    /// the top as #22 (with any points they need, numbered from #200), both starting at `start`
    /// (x, y).
    fn extruded_section_step(curves: &str, start: [f64; 2], h: f64) -> String {
        let [x, y] = start;
        format!(
            r#"ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('extruded section'),'2;1');
FILE_NAME('cylinder.step','2026-12-17T00:00:00',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#10=CARTESIAN_POINT('',(0.,0.,0.));
#11=DIRECTION('',(0.,0.,1.));
#12=DIRECTION('',(1.,0.,0.));
#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);
#20=CARTESIAN_POINT('',(0.,0.,{h:?}));
#21=AXIS2_PLACEMENT_3D('',#20,#11,#12);
{curves}
#30=CARTESIAN_POINT('',({x:?},{y:?},0.));
#31=VERTEX_POINT('',#30);
#32=CARTESIAN_POINT('',({x:?},{y:?},{h:?}));
#33=VERTEX_POINT('',#32);
#34=VECTOR('',#11,1.);
#35=LINE('',#30,#34);
#40=EDGE_CURVE('',#31,#31,#14,.T.);
#41=EDGE_CURVE('',#33,#33,#22,.T.);
#42=EDGE_CURVE('',#31,#33,#35,.T.);
#50=VECTOR('',#11,{h:?});
#51=SURFACE_OF_LINEAR_EXTRUSION('',#14,#50);
#61=ORIENTED_EDGE('',*,*,#40,.T.);
#62=ORIENTED_EDGE('',*,*,#42,.T.);
#63=ORIENTED_EDGE('',*,*,#41,.F.);
#64=ORIENTED_EDGE('',*,*,#42,.F.);
#60=EDGE_LOOP('',(#61,#62,#63,#64));
#65=FACE_OUTER_BOUND('',#60,.T.);
#66=ADVANCED_FACE('',(#65),#51,.T.);
#70=PLANE('',#13);
#71=ORIENTED_EDGE('',*,*,#40,.F.);
#72=EDGE_LOOP('',(#71));
#73=FACE_OUTER_BOUND('',#72,.T.);
#74=ADVANCED_FACE('',(#73),#70,.F.);
#80=PLANE('',#21);
#81=ORIENTED_EDGE('',*,*,#41,.T.);
#82=EDGE_LOOP('',(#81));
#83=FACE_OUTER_BOUND('',#82,.T.);
#84=ADVANCED_FACE('',(#83),#80,.T.);
#90=CLOSED_SHELL('',(#66,#74,#84));
#91=MANIFOLD_SOLID_BREP('cylinder',#90);
#100=APPLICATION_CONTEXT('automotive design');
#101=APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#100);
#102=PRODUCT_CONTEXT('',#100,'mechanical');
#103=PRODUCT('cylinder','cylinder','',(#102));
#104=PRODUCT_DEFINITION_CONTEXT('part definition',#100,'design');
#105=PRODUCT_DEFINITION_FORMATION('','',#103);
#106=PRODUCT_DEFINITION('design','',#105,#104);
#107=PRODUCT_DEFINITION_SHAPE('','',#106);
#108=SHAPE_DEFINITION_REPRESENTATION(#107,#109);
#109=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#91,#13),#110);
#110=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#114)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#111,#112,#113)) REPRESENTATION_CONTEXT('',''));
#111=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#112=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
#113=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());
#114=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#111,'distance_accuracy_value','');
ENDSEC;
END-ISO-10303-21;
"#
        )
    }
}
