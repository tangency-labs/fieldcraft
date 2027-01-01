//! What a drag over the view encloses: the Box tool's rectangle or the Lasso tool's free-hand
//! outline ([`Outline`]), in the view's pixels.
//!
//! An outline crosses itself as soon as its end passes its start, so what it goes round is what it
//! winds round, by the winding number with its edges half-open (K. Hormann, A. Agathos, "The point
//! in polygon problem for arbitrary polygons", Computational Geometry 20(3), 2001, §2).

/// Most points of an outline: enough for one that goes back and forth over a large screen.
pub const MAX_OUTLINE: usize = 4096;

/// Most bands of an outline's height its sides are sorted into.
const MAX_BANDS: usize = 256;

/// Most places where an outline may meet itself, counted from both sides: a scribble drawn back and forth fifty times
/// both ways has 5000. Each is looked at against the outline's sides, so this bounds the work.
const MAX_MEETINGS: usize = 16_384;

/// Shares of a segment this close are one place, met by two sides at their shared point.
const SAME_PLACE: f64 = f64::EPSILON * 16.0;

/// What a drag encloses.
pub enum Area {
    /// The left, right, top and bottom.
    Box([f64; 4]),
    Outline(Outline),
}

impl Area {
    /// The box between two opposite corners, [x0, y0, x1, y1]; `None` for one that is not finite.
    pub fn of_box(r: [f64; 4]) -> Option<Area> {
        r.iter().all(|v| v.is_finite()).then(|| Area::Box([r[0].min(r[2]), r[0].max(r[2]), r[1].min(r[3]), r[1].max(r[3])]))
    }

    /// Whether a point, a segment or a triangle lies in it whole.
    pub fn holds(&self, piece: &[[f64; 2]]) -> bool {
        match self {
            Area::Box([left, right, top, bottom]) => piece.iter().all(|[x, y]| (left..=right).contains(&x) && (top..=bottom).contains(&y)),
            Area::Outline(o) => {
                // A notch may cut between two points that are inside.
                let sides = if piece.len() > 2 { piece.len() } else { piece.len().saturating_sub(1) };
                piece.iter().all(|p| o.winds_round(*p))
                    && piece.iter().zip(piece.iter().cycle().skip(1)).take(sides).all(|(a, b)| o.holds_side(*a, *b))
                    && !matches!(piece, [a, b, c] if o.has_rim_in([*a, *b, *c]))
            }
        }
    }
}

/// A closed free-hand outline: the last point joins the first.
pub struct Outline {
    sides: Vec<[[f64; 2]; 2]>,
    /// The left, right, top and bottom.
    bounds: [f64; 4],
    /// The sides that reach into each band of its height, from the top: a point meets those of its
    /// own band only.
    bands: Vec<Vec<u32>>,
    /// Where it has nothing it winds round on one side: the middle of each such stretch between two
    /// places where it meets itself, in the band of its level.
    rim: Vec<Vec<[f64; 2]>>,
}

/// a × b.
fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn minus(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

/// The point the share `t` of the way from `a` to `b`.
fn between(a: [f64; 2], b: [f64; 2], t: f64) -> [f64; 2] {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
}

/// What the side from `a` to `b` adds to the winding round `p`.
fn crossing([a, b]: &[[f64; 2]; 2], p: [f64; 2]) -> i32 {
    let side = cross(minus(*b, *a), minus(p, *a));
    if a[1] <= p[1] && p[1] < b[1] && side > 0.0 {
        1
    } else if b[1] <= p[1] && p[1] < a[1] && side < 0.0 {
        -1
    } else {
        0
    }
}

impl Outline {
    /// `None` for fewer than three points or more than [`MAX_OUTLINE`], one that is not finite,
    /// points all on one level, or an outline that crosses itself more often than [`MAX_MEETINGS`].
    pub fn new(points: &[[f64; 2]]) -> Option<Outline> {
        if !(3..=MAX_OUTLINE).contains(&points.len()) || !points.iter().flatten().all(|v| v.is_finite()) {
            return None;
        }
        let bounds = points.iter().fold([f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY], |b, [x, y]| {
            [b[0].min(*x), b[1].max(*x), b[2].min(*y), b[3].max(*y)]
        });
        if !(bounds[1] > bounds[0] && bounds[3] > bounds[2]) {
            return None;
        }
        // A point drawn twice makes no side.
        let sides: Vec<[[f64; 2]; 2]> = points.iter().zip(points.iter().cycle().skip(1)).filter(|(a, b)| a != b).map(|(a, b)| [*a, *b]).collect();
        let bands = points.len().min(MAX_BANDS);
        let mut out = Outline { bounds, bands: vec![Vec::new(); bands], rim: vec![Vec::new(); bands], sides };
        for (i, [a, b]) in (0u32..).zip(&out.sides) {
            let reach = out.reach(a[1], b[1]);
            out.bands.get_mut(reach).into_iter().flatten().for_each(|band| band.push(i));
        }
        for middle in out.rim_of()? {
            let band = *out.reach(middle[1], middle[1]).start();
            if let Some(band) = out.rim.get_mut(band) {
                band.push(middle);
            }
        }
        Some(out)
    }

    /// The points of [`Outline::rim`]; `None` past [`MAX_MEETINGS`].
    fn rim_of(&self) -> Option<Vec<[f64; 2]>> {
        let mut out = Vec::new();
        let mut meetings = 0usize;
        for (i, [a, b]) in (0u32..).zip(&self.sides) {
            let met = self.met(*a, *b);
            // A side has one stretch, and one more for each place where it is met on the way.
            meetings = meetings.saturating_add(met.windows(2).filter(|t| t[1] - t[0] > SAME_PLACE).count().saturating_sub(1));
            if meetings > MAX_MEETINGS {
                return None;
            }
            let along = minus(*b, *a);
            let share = |p: [f64; 2]| {
                let from = minus(p, *a);
                (from[0] * along[0] + from[1] * along[1]) / (along[0] * along[0] + along[1] * along[1])
            };
            for t in met.windows(2).filter(|t| t[1] - t[0] > SAME_PLACE) {
                let at = 0.5 * (t[0] + t[1]);
                let middle = between(*a, *b, at);
                // Across a side the count changes by one, and across sides that lie on each other by
                // their sum. Without them it is the count on one face of them; a level side is never
                // counted, and it is then the count just past the level, as the half-open sides have it.
                let (mut this, mut across) = (0, 0);
                for (j, side) in self.near(middle[1], middle[1]) {
                    let [c, d] = *side;
                    let on_line = || cross(along, minus(d, c)) == 0.0 && cross(along, minus(c, *a)) == 0.0;
                    let (from, to) = (share(c), share(d));
                    if j == i || (on_line() && (from.min(to)..=from.max(to)).contains(&at)) {
                        across += if d[1] > c[1] || (d[1] == c[1] && d[0] < c[0]) { 1 } else { -1 };
                    } else {
                        this += crossing(side, middle);
                    }
                }
                if (this == 0) != (this + across == 0) {
                    out.push(middle);
                }
            }
        }
        Some(out)
    }

    /// Whether the rim of what it winds round runs inside a triangle whose sides it does not cross:
    /// a hole that the triangle covers.
    fn has_rim_in(&self, [a, b, c]: [[f64; 2]; 3]) -> bool {
        let (top, bottom) = (a[1].min(b[1]).min(c[1]), a[1].max(b[1]).max(c[1]));
        self.rim.get(self.reach(top, bottom)).into_iter().flatten().flatten().any(|p| {
            let turns = [(a, b), (b, c), (c, a)].map(|(a, b)| cross(minus(b, a), minus(*p, a)));
            turns.iter().all(|t| *t > 0.0) || turns.iter().all(|t| *t < 0.0)
        })
    }

    /// The bands between two levels.
    fn reach(&self, a: f64, b: f64) -> std::ops::RangeInclusive<usize> {
        let [_, _, top, bottom] = self.bounds;
        let last = self.bands.len().saturating_sub(1);
        // A level above the first band is in it, and one below the last in that.
        let band = |y: f64| (((y - top) / (bottom - top) * self.bands.len() as f64).max(0.0) as usize).min(last);
        band(a.min(b))..=band(a.max(b))
    }

    /// The sides in the bands between two levels, each once, with their places in `sides`.
    fn near(&self, a: f64, b: f64) -> impl Iterator<Item = (u32, &[[f64; 2]; 2])> {
        let reach = self.reach(a, b);
        let (first, last) = (*reach.start(), *reach.end());
        let bands = self.bands.get(reach).unwrap_or_default();
        // Where the bands hold the long sides over and over, it is quicker to look at every side.
        let every = first < last && bands.iter().map(Vec::len).sum::<usize>() > self.sides.len();
        let (bands, sides): (&[Vec<u32>], &[[[f64; 2]; 2]]) = if every { (&[], &self.sides) } else { (bands, &[]) };
        let in_bands = (first..).zip(bands).flat_map(move |(band, held)| {
            // A side comes in the first of these bands that it reaches.
            held.iter().filter_map(move |i| {
                let side = self.sides.get(*i as usize)?;
                (first == last || band == first.max(*self.reach(side[0][1], side[1][1]).start())).then_some((*i, side))
            })
        });
        in_bands.chain((0u32..).zip(sides).filter(move |(_, [c, d])| {
            let held = self.reach(c[1], d[1]);
            *held.start() <= last && *held.end() >= first
        }))
    }

    fn winds_round(&self, p: [f64; 2]) -> bool {
        let [left, right, top, bottom] = self.bounds;
        if !((left..=right).contains(&p[0]) && (top..=bottom).contains(&p[1])) {
            return false;
        }
        self.winding(p) != 0
    }

    /// How many times it goes round `p`, which is within its bounds.
    fn winding(&self, p: [f64; 2]) -> i32 {
        // One band, where a side comes once.
        self.near(p[1], p[1]).map(|(_, side)| crossing(side, p)).sum()
    }

    /// Where the segment from `p` to `q` meets the outline, as shares of its length in order, with its
    /// ends 0 and 1.
    fn met(&self, p: [f64; 2], q: [f64; 2]) -> Vec<f64> {
        let along = minus(q, p);
        let mut met = vec![0.0, 1.0];
        for (_, [a, b]) in self.near(p[1], q[1]) {
            let (side, from) = (minus(*b, *a), minus(*a, p));
            let turn = cross(along, side);
            // Parallel to it, the outline is met by the sides next to this one.
            if turn == 0.0 {
                continue;
            }
            let (t, u) = (cross(from, side) / turn, cross(from, along) / turn);
            if (0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u) {
                met.push(t);
            }
        }
        met.sort_by(f64::total_cmp);
        met
    }

    /// Whether the segment between two points inside stays inside: between the places where it meets
    /// the outline it is all on one side of it.
    fn holds_side(&self, p: [f64; 2], q: [f64; 2]) -> bool {
        let met = self.met(p, q);
        met.len() == 2 || met.windows(2).all(|t| t[1] - t[0] <= SAME_PLACE || self.winds_round(between(p, q, 0.5 * (t[0] + t[1]))))
    }
}

/// Add `p` to an outline being drawn, unless it is within `step` of the last point. A full outline
/// gives up every other point first.
pub fn draw_on(outline: &mut Vec<egui::Pos2>, p: egui::Pos2, step: f32) {
    if outline.last().is_some_and(|last| last.distance(p) < step) {
        return;
    }
    if outline.len() >= MAX_OUTLINE {
        let mut keep = false;
        outline.retain(|_| {
            keep = !keep;
            keep
        });
    }
    outline.push(p);
}

/// Draw the outline on through a frame's `events`, up to where the left button is let go: the pointer
/// may move on in the same frame.
pub fn follow(outline: &mut Vec<egui::Pos2>, events: &[egui::Event], step: f32) {
    for e in events {
        match e {
            egui::Event::PointerMoved(p) => draw_on(outline, *p, step),
            egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed: false, .. } => {
                draw_on(outline, *pos, step);
                return;
            }
            _ => {}
        }
    }
}

/// The outline of a drag that shows in this frame's `events`: from its press, among them or in an
/// earlier frame at `press`, through the moves since.
pub fn begin(events: &[egui::Event], press: Option<egui::Pos2>, step: f32) -> Vec<egui::Pos2> {
    let pressed = events.iter().enumerate().rev().find_map(|(i, e)| match e {
        egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed: true, .. } => Some((i + 1, *pos)),
        _ => None,
    });
    let (from, start) = match (pressed, press) {
        (Some(p), _) => p,
        (None, Some(p)) => (0, p),
        (None, None) => return Vec::new(),
    };
    let mut outline = vec![start];
    follow(&mut outline, events.get(from..).unwrap_or_default(), step);
    outline
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A band drawn round a ring whose ends overlap: a triangle over the ring's hole, with its
    /// corners and sides on the band, is not held; one on the band is, over the overlap too.
    #[test]
    fn a_hole_keeps_out_the_triangle_over_it() {
        let at = |r: f64, degrees: i32| {
            let (s, c) = f64::from(degrees).to_radians().sin_cos();
            [100.0 + r * c, 100.0 + r * s]
        };
        let ring: Vec<[f64; 2]> = (0..=37).map(|k| at(50.0, 10 * k)).chain((0..=37).rev().map(|k| at(20.0, 10 * k))).collect();
        let back: Vec<[f64; 2]> = ring.iter().rev().copied().collect();
        for o in [outline(&ring), outline(&back)] {
            // Its sides pass 22 from the centre, outside the hole.
            let over = [at(44.0, 30), at(44.0, 150), at(44.0, 270)];
            assert!(over.iter().all(|p| o.holds(&[*p])) && o.holds(&over[..2]), "its corners and a side are on the band");
            assert!(!o.holds(&over) && !o.holds(&[[100.0, 100.0]]));
            assert!(o.holds(&[at(30.0, 90), at(40.0, 85), at(40.0, 95)]));
            assert!(o.holds(&[at(30.0, 5), at(40.0, -5), at(40.0, 15)]), "over the overlap, which is inside on both sides");
        }
    }

    /// The outline starts at the press, takes the moves of the first frame, and ends at the release.
    #[test]
    fn an_outline_is_drawn_from_the_press_to_the_release() {
        use egui::{Event, pos2};
        let button = |x: f32, pressed: bool| Event::PointerButton {
            pos: pos2(x, 0.0),
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: egui::Modifiers::NONE,
        };
        let moved = |x: f32| Event::PointerMoved(pos2(x, 0.0));
        let xs = |o: &[egui::Pos2]| o.iter().map(|p| p.x).collect::<Vec<_>>();
        // The press came in an earlier frame.
        let mut o = begin(&[moved(10.0), moved(20.0)], Some(pos2(0.0, 0.0)), 2.0);
        assert_eq!(xs(&o), [0.0, 10.0, 20.0]);
        follow(&mut o, &[moved(30.0), button(40.0, false), moved(50.0)], 2.0);
        assert_eq!(xs(&o), [0.0, 10.0, 20.0, 30.0, 40.0]);
        // The press and the release are both in this one, after another drag's release.
        let events = [moved(1.0), button(2.0, false), button(5.0, true), moved(15.0), button(25.0, false), moved(35.0)];
        assert_eq!(xs(&begin(&events, None, 2.0)), [5.0, 15.0, 25.0]);
        assert!(begin(&[], None, 2.0).is_empty());
    }

    fn outline(points: &[[f64; 2]]) -> Area {
        Area::Outline(Outline::new(points).unwrap())
    }

    /// A U open at the top: its arms hold what stands in them, and nothing that reaches over the notch.
    #[test]
    fn a_notch_keeps_out_what_crosses_it() {
        let u = outline(&[[0.0, 0.0], [10.0, 0.0], [10.0, 20.0], [20.0, 20.0], [20.0, 0.0], [30.0, 0.0], [30.0, 30.0], [0.0, 30.0]]);
        assert!(u.holds(&[[5.0, 5.0]]) && u.holds(&[[25.0, 5.0]]) && !u.holds(&[[15.0, 5.0]]));
        assert!(!u.holds(&[[5.0, 5.0], [25.0, 5.0]]), "both ends are inside, the middle is not");
        assert!(u.holds(&[[5.0, 25.0], [25.0, 25.0]]) && u.holds(&[[5.0, 5.0], [5.0, 25.0], [8.0, 15.0]]));
        assert!(!u.holds(&[[5.0, 5.0], [25.0, 5.0], [15.0, 28.0]]));
        assert!(!u.holds(&[[5.0, 5.0], [5.0, -5.0]]) && !u.holds(&[[40.0, 15.0]]));
    }

    /// An outline whose end runs past its start, and one drawn the other way round, hold the same.
    #[test]
    fn an_outline_that_crosses_itself_holds_what_it_goes_round() {
        let square = [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
        let past: Vec<[f64; 2]> = square.into_iter().chain([[0.0, 0.0], [12.0, -0.5], [12.0, 8.0]]).collect();
        let back: Vec<[f64; 2]> = past.iter().rev().copied().collect();
        for o in [outline(&past), outline(&back)] {
            assert!(o.holds(&[[5.0, 2.0]]) && o.holds(&[[10.0, 10.0]]) && o.holds(&[[2.0, 10.0], [18.0, 3.0]]));
            assert!(!o.holds(&[[22.0, 10.0]]));
        }
    }

    /// A line drawn inwards and back encloses nothing and leaves no hole.
    #[test]
    fn a_line_drawn_there_and_back_is_no_rim() {
        let square = [[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0], [0.0, 0.0]];
        for tip in [[50.0, 50.0], [50.0, 20.0]] {
            let there_and_back: Vec<[f64; 2]> = square.into_iter().chain([tip, [0.0, 0.0]]).collect();
            assert!(outline(&there_and_back).holds(&[[10.0, 10.0], [60.0, 10.0], [10.0, 60.0]]), "{tip:?}");
        }
    }

    /// A circle of many points, against its equation; a point level with a corner is counted once.
    #[test]
    fn a_round_outline_holds_what_is_within_its_radius() {
        let circle: Vec<[f64; 2]> = (0..720)
            .map(|k| {
                let (s, c) = (f64::from(k).to_radians() * 0.5).sin_cos();
                [100.0 + 50.0 * c, 100.0 + 50.0 * s]
            })
            .collect();
        let o = outline(&circle);
        for i in 0..40 {
            for j in 0..40 {
                let p = [45.0 + 2.75 * f64::from(i), 45.0 + 2.75 * f64::from(j)];
                let r = (p[0] - 100.0).hypot(p[1] - 100.0);
                if (r - 50.0).abs() > 0.01 {
                    assert_eq!(o.holds(&[p]), r < 50.0, "{p:?}");
                }
            }
        }
        assert!(o.holds(&[[100.0, 100.0]]) && o.holds(&[[60.0, 100.0], [140.0, 100.0]]));
    }

    #[test]
    fn outlines_that_enclose_nothing_are_none() {
        let p = [1.0, 2.0];
        for bad in
            [vec![], vec![p; 2], vec![p; 9], vec![[0.0, 1.0], [5.0, 1.0], [9.0, 1.0]], vec![p, [f64::NAN, 0.0], [3.0, 9.0]], vec![p; MAX_OUTLINE + 1]]
        {
            assert!(Outline::new(&bad).is_none(), "{} points", bad.len());
        }
        assert!(Area::of_box([0.0, f64::INFINITY, 1.0, 1.0]).is_none());
        assert!(Area::of_box([5.0, 6.0, 1.0, 2.0]).unwrap().holds(&[[1.0, 2.0], [5.0, 6.0], [3.0, 4.0]]));
    }

    /// A zigzag whose every side crosses most others meets itself too often: it encloses nothing, and says so at once.
    /// In one of 64 points each side is found once, near any level.
    #[test]
    fn a_scribble_is_bounded() {
        let zigzag = |n: usize| -> Vec<[f64; 2]> {
            (0..n).map(|i| [((i * 7919) % n) as f64 * 1000.0 / n as f64, if i % 2 == 0 { 0.0 } else { 1000.0 }]).collect()
        };
        assert!(Outline::new(&zigzag(MAX_OUTLINE)).is_none() && Outline::new(&zigzag(512)).is_none());
        let o = Outline::new(&zigzag(64)).unwrap();
        for (from, to) in [(0.0, 1000.0), (100.0, 130.0), (500.0, 500.0)] {
            let mut found: Vec<u32> = o.near(from, to).map(|(i, _)| i).collect();
            let all = found.len();
            found.sort_unstable();
            found.dedup();
            assert_eq!((found.len(), all), (o.sides.len(), o.sides.len()), "each side once between {from} and {to}");
        }
    }

    /// Short sides in many bands are each found once.
    #[test]
    fn the_sides_near_a_level_come_once() {
        let circle: Vec<[f64; 2]> = (0..90)
            .map(|k| {
                let (s, c) = f64::from(4 * k).to_radians().sin_cos();
                [100.0 + 50.0 * c, 100.0 + 50.0 * s]
            })
            .collect();
        let o = Outline::new(&circle).unwrap();
        for (from, to) in [(60.0, 75.0), (50.0, 150.0), (100.0, 100.0)] {
            let mut found: Vec<u32> = o.near(from, to).map(|(i, _)| i).collect();
            found.sort_unstable();
            let reach = o.reach(from, to);
            let want: Vec<u32> = (0u32..)
                .zip(&o.sides)
                .filter(|(_, [a, b])| {
                    let held = o.reach(a[1], b[1]);
                    held.start() <= reach.end() && held.end() >= reach.start()
                })
                .map(|(i, _)| i)
                .collect();
            assert_eq!(found, want, "between {from} and {to}");
        }
    }

    #[test]
    fn a_drawn_outline_stays_within_its_cap() {
        let mut o = Vec::new();
        for k in 0..3 * MAX_OUTLINE {
            draw_on(&mut o, egui::pos2(3.0 * k as f32, 0.0), 2.0);
            draw_on(&mut o, egui::pos2(3.0 * k as f32 + 1.0, 0.0), 2.0);
        }
        assert!(o.len() <= MAX_OUTLINE && o.len() > MAX_OUTLINE / 2);
        assert!(o.iter().all(|p| p.x % 3.0 == 0.0), "a point close to the last is left out");
        assert_eq!(o.first().map(|p| p.x), Some(0.0));
    }
}
