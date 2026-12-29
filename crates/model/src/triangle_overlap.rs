//! Orthogonal projection and Sutherland–Hodgman clipping of two triangles.
//! I. E. Sutherland and G. W. Hodgman, "Reentrant polygon clipping", CACM 17 (1974), 32–42.
//! Both triangles and the tolerance use the same length unit.

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// What the cuts of a polygon are rounded by, as a part of the size S of its two pieces: the
/// largest coordinate of their corners from the first corner of the first.
/// It is counted from the operations of [`projected_overlap`], each right to half of ε of its result, to
/// first order, as how far a corner may come to lie beyond a side of the first piece. Seen
/// along the normal, a corner of the second piece has coordinates of (1 + √3) S at most, its
/// own and its distance from the plane, and so has every corner that is cut between two.
/// - 4.1 ε S, a corner of the second piece in the plane of the first: its coordinates from
///   the first corner (a rounding of S), less the normal times its distance (a rounding of
///   √3 S at most for the product, and one of (1 + √3) S for the difference), over the three
///   coordinates: (3 + 3√3) / 2.
/// - 0.9 ε S, the corner of the first piece that a side starts at: a rounding of S in each
///   coordinate, √3 / 2.
/// - 26.1 ε S, the side of a side that a corner is on: the triple product of the side, the
///   corner from the side's start and the normal is six products of three numbers, each with
///   seven roundings (the side, the corner, their product, the difference of two products,
///   the product with the normal, two sums). They sum to at most twice the length of the
///   side times the largest coordinate of the corner from the start, (2 + √3) S, which over
///   the length of the side is a height of 7 (2 + √3).
/// - 21.3 ε S for each of the five cuts a corner may go through (the three sides, the two
///   of the tolerance): the corner between two, `from + t (to − from)`, has four roundings
///   of the step (two of `t`, the difference, the product), which is 2 (1 + √3) S at most,
///   and one of itself, over the three coordinates: 9 (3 + √3) / 2.
///
/// The sum is 137.6.
pub const SLIVER: f64 = 138.0 * f64::EPSILON;
/// The part of a convex polygon where `value`, which is linear over it, is not negative. A
/// corner carries a fourth number that is cut with it.
fn kept(polygon: &[[f64; 4]], value: impl Fn(&[f64; 4]) -> f64) -> Vec<[f64; 4]> {
    let mut out = Vec::with_capacity(polygon.len() + 1);
    for (at, from) in polygon.iter().enumerate() {
        let Some(to) = polygon.get((at + 1) % polygon.len()) else { continue };
        let (here, there) = (value(from), value(to));
        if here >= 0.0 {
            out.push(*from);
        }
        if (here >= 0.0) != (there >= 0.0) {
            let t = here / (here - there);
            out.push([0, 1, 2, 3].map(|i| from[i] + t * (to[i] - from[i])));
        }
    }
    out
}

/// Project `second` along the unit `normal` of `first`. Clip it to `first` and to
/// the closed band within `tolerance` of its plane. Each corner is `[x, y, z, h]`
/// relative to the first corner of `first`, with signed distance `h` along `normal`.
/// A degenerate polygon may have repeated or collinear corners.
pub fn projected_overlap(first: &[[f64; 3]; 3], normal: [f64; 3], second: &[[f64; 3]; 3], tolerance: f64) -> Vec<[f64; 4]> {
    let origin = first[0];
    let (a, b, c) = ([0.0; 3], sub(first[1], origin), sub(first[2], origin));
    // The corners of `first` may run either way about its normal.
    let turn = dot(cross(b, c), normal);
    if !(turn != 0.0 && turn.is_finite()) {
        return Vec::new();
    }
    let turn = turn.signum();
    // `second` in the plane of `first`, each corner with how far it was from it.
    let mut polygon: Vec<[f64; 4]> = (second.iter())
        .map(|corner| {
            let corner = sub(*corner, origin);
            let apart = dot(corner, normal);
            [corner[0] - apart * normal[0], corner[1] - apart * normal[1], corner[2] - apart * normal[2], apart]
        })
        .collect();
    // The three sides of `first`, then the two sides of the tolerance.
    for cut in 0..5 {
        polygon = match [(a, b), (b, c), (c, a)].get(cut) {
            Some(&(from, to)) => {
                let edge = sub(to, from);
                kept(&polygon, |corner| turn * dot(cross(edge, sub([corner[0], corner[1], corner[2]], from)), normal))
            }
            None if cut == 3 => kept(&polygon, |corner| tolerance - corner[3]),
            None => kept(&polygon, |corner| tolerance + corner[3]),
        };
        if polygon.len() < 3 {
            return Vec::new();
        }
    }
    polygon
}

/// The rounding in a cut, measured as a height in the plane of the first triangle.
pub fn cut_roundoff(first: &[[f64; 3]; 3], second: &[[f64; 3]; 3]) -> f64 {
    let size = first.iter().chain(second).flat_map(|corner| sub(*corner, first[0])).fold(0.0f64, |most, x| most.max(x.abs()));
    SLIVER * size
}

/// Twice the area if the height on the longest side exceeds `least`.
pub fn doubled_area(corners: &[[f64; 3]; 3], least: f64) -> Option<f64> {
    let doubled = cross(sub(corners[1], corners[0]), sub(corners[2], corners[0]));
    let doubled = dot(doubled, doubled).sqrt();
    // Twice the area is the longest side times the height on it.
    let longest = [(0, 1), (1, 2), (2, 0)]
        .map(|(from, to)| sub(corners[to], corners[from]))
        .iter()
        .fold(0.0f64, |most, side| most.max(dot(*side, *side).sqrt()));
    (doubled > least * longest && doubled.is_finite()).then_some(doubled)
}
