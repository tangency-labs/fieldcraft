//! Zero-thickness planar sheets on lattice faces, across the whole box or part of it.
//!
//! A diagonal link crosses the sheet's plane on the line between two columns of cells. At a free edge that line is the
//! edge itself, which belongs to the sheet: the link bounces back, and so does the one the other way, so no mass is
//! gained or lost there.
//!
//! A slip sheet reflects a diagonal link specularly, as a slip face of the box does: the population comes from the cell
//! beside, on the same side, with its component along the normal turned round. That needs the sheet in both columns; at
//! its edges the link bounces back.
//!
//! A sheet may run up to an obstacle, along its surface or through it. A face of the sheet with a solid cell on either
//! side passes no heat of its own: the fluid there meets the obstacle, with the obstacle's thermal condition
//! (`Baffle::meet`). The links that cross the sheet's plane into a solid cell bounce back at rest, as those into the
//! corner of an obstacle and a box wall do: the sheet lies over the obstacle there, whatever way its own face moves.
//!
//! Halfway no-slip bounce-back uses Ladd (1994); the scalar boundary uses the
//! anti-bounce-back relation of the double-distribution scheme (Krüger et al.,
//! 2017, ch. 8) with Fourier's law through the sheet (Incropera et al. 2011,
//! §3.1); see docs/solvers/literature.md, C3.1 and C9. For the two outgoing
//! populations a and b, the incoming populations are a-H and b+H. With D3Q7
//! weight 1/8 the two surface temperatures are 8a-4H and 8b+4H. Fourier's law
//! H = G (T_low-T_high) therefore gives H = (a-b) G/(G+1/8).
//! This bounded mixing conserves heat pairwise, including at zero conductance,
//! without an explicit thermal time-step restriction or a fictitious solid cell.
//!
//! A sheet that also conducts along itself has a temperature of its own on each face, halfway through its thickness
//! ([`Lateral`]). Half the through resistance is on either side of it, so with S the sheet's temperature over 8 the
//! low side gives it B (a-S) and the high side B (b-S), where B = 16G/(1+8G). The sheet stores no heat: at each
//! face what the two sides give it leaves along it, by the five-point finite-volume conduction (Patankar 1980, ch. 4)
//! with K = conductivity * thickness between the centres of neighbouring faces. No heat leaves by its edges.
//! That balance, (2B + 8K n) S - 8K sum(S of the n neighbours) = B (a+b), is solved every step by conjugate gradients
//! (Hestenes and Stiefel 1952), from the last step's temperatures. With K = 0 it is the exchange above.

use crate::flow::Group;
use crate::setup::Setup;
use crate::voxel::Grid;
use crate::{Error, Result};

/// Final area averages on a baffle's low/high coordinate sides, in SI.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct BaffleResult {
    pub name: String,
    pub area: f64,
    /// Surface temperatures, low side then high side, in kelvin (with heat only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<[f64; 2]>,
    /// Heat flux into the sheet from each fluid side, W/m²; (with heat only). Like the temperatures, a mean over the
    /// faces whose cell on that side is not an inlet's or outlet's: equal and opposite where the sides have the same ones
    /// and the sheet does not conduct along itself, which moves heat between the faces counted and those left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat_flux: Option<[f64; 2]>,
}

/// Why a device refuses a sheet that conducts along itself.
pub const ALONG_ON_DEVICE: &str =
    "conduction along a thin wall (`in_plane_conductivity` of `baffles`) is not supported on the GPU yet: solve on the CPU (`backend: \"cpu\"`)";

/// Most iterations of [`Lateral::solve`] in one step; past it the run stops with an error.
const MAX_ITERATIONS: usize = 20_000;

/// The residual at which [`Lateral::solve`] stops, over the largest terms of a face's balance: a few times their rounding.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// The most a sheet may conduct between two faces over what a side gives a face ([`Lateral::along`] over
/// [`Lateral::side`]). The heat along the sheet is a difference of temperatures that are rounded, so over a face's four
/// neighbours it is uncertain by 4 ε times this ratio of what the sides give: here below 1e-6 of it. Above, the sheet is
/// one temperature to well within what the flow resolves.
const MOST_ALONG: f64 = 1e9; // unit-factors: a ratio, along the sheet to across a cell

/// No neighbour that way: an edge of the sheet or an obstacle.
const NO_FACE: u32 = u32::MAX;

/// The conduction along a sheet, over the faces that have fluid on both sides.
#[derive(Debug, Clone, Default)]
struct Lateral {
    /// Heat a side gives a face per unit of its population above the sheet's (B of the module docs).
    side: f64,
    /// Heat between two neighbouring faces per unit of [`Lateral::sheet`] (8K of the module docs).
    along: f64,
    /// The cells either side of each face, low side first.
    cells: Vec<[u32; 2]>,
    /// The faces beside each face, or [`NO_FACE`].
    beside: Vec<[u32; 4]>,
    /// Each face's temperature over 8.
    sheet: Vec<f64>,
    /// The two sides' populations, added.
    sum: Vec<f64>,
    residual: Vec<f64>,
    direction: Vec<f64>,
    image: Vec<f64>,
}

impl Lateral {
    /// The heat that leaves face `i` along the sheet, and how many faces it goes to.
    fn leaving(&self, x: &[f64], i: usize) -> (f64, f64) {
        let here = x.get(i).copied().unwrap_or(0.0);
        let (mut out, mut n) = (0.0, 0.0);
        for other in self.beside.get(i).into_iter().flatten().filter(|o| **o != NO_FACE) {
            // Equal and opposite to what the other face finds, to the last bit.
            out += self.along * (here - x.get(*other as usize).copied().unwrap_or(0.0));
            n += 1.0;
        }
        (out, n)
    }

    /// The largest difference between face `i` and one beside it.
    fn steepest(&self, x: &[f64], i: usize) -> f64 {
        let at = |i: usize| x.get(i).copied().unwrap_or(0.0);
        self.beside.get(i).into_iter().flatten().filter(|o| **o != NO_FACE).map(|o| (at(i) - at(*o as usize)).abs()).fold(0.0, f64::max)
    }

    /// The balance's left side at `x`, for face `i`.
    fn balance(&self, x: &[f64], i: usize) -> f64 {
        2.0 * self.side * x.get(i).copied().unwrap_or(0.0) + self.leaving(x, i).0
    }

    /// Solves the balance for [`Lateral::sheet`] from what it holds, by conjugate gradients with the diagonal as the
    /// preconditioner.
    fn solve(&mut self) -> Result<()> {
        let mut x = std::mem::take(&mut self.sheet);
        let mut r = std::mem::take(&mut self.residual);
        let mut p = std::mem::take(&mut self.direction);
        let mut image = std::mem::take(&mut self.image);
        let converged = self.iterate(&mut x, &mut r, &mut p, &mut image);
        (self.sheet, self.residual, self.direction, self.image) = (x, r, p, image);
        if converged { Ok(()) } else { Err(Error::Unstable("the conduction along a baffle did not converge".into())) }
    }

    fn iterate(&self, x: &mut [f64], r: &mut [f64], p: &mut [f64], image: &mut [f64]) -> bool {
        let diagonal =
            |i: usize| 2.0 * self.side + self.along * self.beside.get(i).map_or(0.0, |b| b.iter().filter(|o| **o != NO_FACE).count() as f64);
        let mut largest: f64 = 0.0;
        for (i, r) in r.iter_mut().enumerate() {
            let sum = self.sum.get(i).copied().unwrap_or(0.0);
            *r = self.side * sum - self.balance(x, i);
            largest = largest.max(sum.abs()).max(x.get(i).map_or(0.0, |x| x.abs()));
        }
        let sides = ROUNDING * 2.0 * self.side * largest;
        // A face's terms along the sheet are of its differences from its neighbours, not of its temperature: a bound by that
        // would pass a sheet that has not begun to warm where it conducts far better along itself than through itself.
        // An overflowed bound would pass any residual.
        if !sides.is_finite() {
            return false;
        }
        // Not `<=` alone: a value that is not finite never converges.
        let small = |r: f64, bound: f64| bound.is_finite() && r.abs() <= bound;
        let done = |x: &[f64], r: &[f64]| {
            r.iter().enumerate().all(|(i, r)| small(*r, sides) || small(*r, sides + ROUNDING * self.along * self.steepest(x, i)))
        };
        if done(x, r) {
            return true;
        }
        let mut rz = 0.0;
        for (i, (p, r)) in p.iter_mut().zip(r.iter()).enumerate() {
            *p = r / diagonal(i);
            rz += *p * r;
        }
        for _ in 0..MAX_ITERATIONS {
            let mut curvature = 0.0;
            for (i, v) in image.iter_mut().enumerate() {
                *v = self.balance(p, i);
                curvature += *v * p.get(i).copied().unwrap_or(0.0);
            }
            let step = rz / curvature;
            if !step.is_finite() {
                return false;
            }
            for ((x, r), (p, v)) in x.iter_mut().zip(r.iter_mut()).zip(p.iter().zip(image.iter())) {
                *x += step * p;
                *r -= step * v;
            }
            if done(x, r) {
                return true;
            }
            let last = rz;
            rz = r.iter().enumerate().map(|(i, r)| r * r / diagonal(i)).sum();
            let keep = rz / last;
            for (i, (p, r)) in p.iter_mut().zip(r.iter()).enumerate() {
                *p = r / diagonal(i) + keep * *p;
            }
        }
        false
    }
}

/// The conductive exchange of a sheet in a flow with heat.
#[derive(Debug, Clone, Copy)]
struct Exchange {
    mix: f64,
    zero: f64,
    scale: f64,
}

/// What a sheet's two sides exchange with it in one step, low side first, over the faces whose cell on that side keeps it.
#[derive(Debug, Default)]
struct Tally {
    faces: usize,
    kept: [usize; 2],
    temperature: [f64; 2],
    heat: [f64; 2],
}

impl Tally {
    /// Adds a face: the cells either side of it, what leaves them towards the sheet and the heat they give it.
    fn add(&mut self, cells: [usize; 2], out: [f64; 2], given: [f64; 2], reset: &[u32]) {
        self.faces += 1;
        let sides = self.kept.iter_mut().zip(&mut self.temperature).zip(&mut self.heat);
        for (((kept, temperature), heat), (cell, (out, given))) in sides.zip(cells.into_iter().zip(out.into_iter().zip(given))) {
            if u32::try_from(cell).is_ok_and(|c| reset.binary_search(&c).is_ok()) {
                continue;
            }
            *kept += 1;
            *temperature += 8.0 * out - 4.0 * given;
            *heat += given;
        }
    }

    /// Writes the sides' means to `result` and their heat to `heat`. A side with no face to report keeps its last means.
    fn report(&self, result: &mut BaffleResult, zero: f64, scale: f64, heat: &mut [f64]) {
        let (temperature, flux) = (result.temperature.unwrap_or_default(), result.heat_flux.unwrap_or_default());
        let mean = |side: usize, sum: [f64; 2], last: f64, to: &dyn Fn(f64) -> f64| match self.kept[side] {
            0 => last,
            kept => to(sum[side] / kept as f64),
        };
        let face = result.area / self.faces.max(1) as f64;
        result.temperature = Some(std::array::from_fn(|side| mean(side, self.temperature, temperature[side], &|t| t + zero)));
        result.heat_flux = Some(std::array::from_fn(|side| mean(side, self.heat, flux[side], &|h| h * scale / face)));
        for (to, value) in heat.iter_mut().zip(self.heat) {
            *to = value;
        }
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Baffle {
    pub axis: usize,
    pub layer: usize,
    /// The cells it lies along, half-open, on the two axes after its normal.
    span: [[usize; 2]; 2],
    /// The box's cells on those axes where it is periodic.
    wrap: [Option<usize>; 2],
    pub group: u32,
    /// Whether it reflects the flow specularly instead of bouncing it back.
    slip: bool,
    /// Whether each face, in [`Baffle::each_face`]'s order, has fluid on both sides; empty where all have.
    live: Vec<bool>,
    exchange: Option<Exchange>,
    /// The conduction along it, where it has one.
    lateral: Option<Lateral>,
    pub result: BaffleResult,
}

impl Baffle {
    /// Saves or restores what the sheet carries between steps: the temperatures and heat flux of the last one, which a
    /// result reports. The rest is fixed by the setup.
    pub fn checkpoint(&mut self, a: &mut dyn crate::checkpoint::Archive) -> Result<()> {
        for pair in [&mut self.result.temperature, &mut self.result.heat_flux] {
            let mut known = pair.is_some();
            crate::checkpoint::boolean(a, &mut known)?;
            let mut values = pair.unwrap_or_default();
            if known {
                for v in &mut values {
                    crate::checkpoint::f64(a, v)?;
                }
            }
            *pair = known.then_some(values);
        }
        if let Some(l) = &mut self.lateral {
            // The next step's solve starts from them.
            let faces = l.cells.len();
            crate::checkpoint::doubles(a, &mut l.sheet, faces)?;
        }
        Ok(())
    }

    pub fn prepare(setup: &Setup, groups: &mut Vec<Group>) -> Result<Vec<Self>> {
        let mut out = Vec::new();
        for b in &setup.domain.baffles {
            let axis = b.axis.index();
            let sheet = setup.domain.sheet_cells(b).map_err(|e| Error::Invalid(format!("baffle `{}`: {e}", b.name)))?;
            let cells = |a: usize| sheet.get(a).copied().unwrap_or_default().map(|l| usize::try_from(l).unwrap_or(0));
            let [layer, _] = cells(axis);
            let tangents = [(axis + 1) % 3, (axis + 2) % 3];
            let span = tangents.map(cells);
            if layer == 0 || layer >= setup.grid.cells.get(axis).copied().unwrap_or(0) {
                return Err(Error::Invalid(format!("baffle `{}` must lie on an interior lattice face", b.name)));
            }
            let exchange = match &setup.thermal {
                Some(t) => {
                    // G = conductance * dt/(rho cp dx), using the setup's power scale.
                    let g = b.conductance * setup.grid.spacing * setup.grid.spacing / t.heat_scale;
                    if !g.is_finite() || (b.conductance > 0.0 && g <= 0.0) {
                        return Err(Error::Invalid(format!("baffle `{}` conductance does not fit this lattice", b.name)));
                    }
                    Some(Exchange { mix: g / (g + 0.125), zero: t.zero, scale: t.heat_scale })
                }
                None => None,
            };
            let lateral = match (&setup.thermal, b.sheet_conductance()) {
                (Some(t), Some(along)) => {
                    let g = b.conductance * setup.grid.spacing * setup.grid.spacing / t.heat_scale;
                    let (side, along) = (16.0 * g / (1.0 + 8.0 * g), 8.0 * along / t.heat_scale);
                    // A conductance so large that 8G overflows is refused above with G itself.
                    if !(side.is_finite() && side > 0.0 && along.is_finite() && along > 0.0) {
                        return Err(Error::Invalid(format!("baffle `{}` conduction along the sheet does not fit this lattice", b.name)));
                    }
                    if along > MOST_ALONG * side {
                        return Err(Error::Invalid(format!(
                            "baffle `{}` conducts {:.1e} times better along itself than its sides give it heat, above {MOST_ALONG:e}: the heat along it cannot be resolved; lower `in_plane_conductivity` or raise `conductance`",
                            b.name,
                            along / side
                        )));
                    }
                    Some(Lateral { side, along, ..Lateral::default() })
                }
                _ => None,
            };
            let group = groups.len() as u32;
            for side in ["low", "high"] {
                groups.push(Group { name: format!("baffle/{}/{side}", b.name), body: None });
            }
            let faces: usize = span.iter().map(|[lo, hi]| hi.saturating_sub(*lo)).product();
            out.push(Self {
                axis,
                layer,
                span,
                wrap: tangents.map(|a| setup.grid.cells.get(a).copied().filter(|_| setup.domain.faces.periodic(a))),
                group,
                slip: b.slip,
                live: Vec::new(),
                exchange,
                lateral,
                result: BaffleResult {
                    name: b.name.clone(),
                    area: faces as f64 * setup.grid.spacing * setup.grid.spacing,
                    temperature: setup.thermal.as_ref().map(|t| [t.initial_temperature + t.zero; 2]),
                    heat_flux: exchange.map(|_| [0.0; 2]),
                },
            });
        }
        Ok(out)
    }

    /// Whether the fluid slides along it.
    pub fn slip(&self) -> bool {
        self.slip
    }

    /// Whether the sheet lies between the cells `a` and `b`, side by side along one axis.
    pub fn separates(&self, a: [usize; 3], b: [usize; 3]) -> bool {
        let (lo, hi) = (a[self.axis].min(b[self.axis]), a[self.axis].max(b[self.axis]));
        lo + 1 == self.layer
            && hi == self.layer
            && self.span.iter().enumerate().all(|(k, &[from, to])| (from..to).contains(&a[(self.axis + 1 + k) % 3]))
    }

    /// The source coordinate is unwrapped: crossing a tangential periodic seam
    /// does not change which side of this sheet owns a diagonal population. Beyond
    /// the sheet's edges, `None`: a link passes when neither of its columns has the sheet.
    pub fn group_for(&self, p: [usize; 3], c: [i32; 3]) -> Option<u32> {
        let dest = p[self.axis] as i64;
        let source = dest - i64::from(c[self.axis]);
        let plane = self.layer as i64;
        let crosses = (dest < plane) != (source < plane) && (self.covers(p, c, 0) || self.covers(p, c, 1));
        crosses.then_some(self.group + u32::from(dest >= plane))
    }

    /// Whether the sheet lies over the column of the cell `back` links before `p` along `c`.
    fn covers(&self, p: [usize; 3], c: [i32; 3], back: i64) -> bool {
        self.span.iter().zip(self.wrap).enumerate().all(|(k, (&[lo, hi], wrap))| {
            let t = (self.axis + 1 + k) % 3;
            let at = p[t] as i64 - back * i64::from(c[t]);
            let at = wrap.map_or(at, |n| at.rem_euclid(n as i64));
            lo as i64 <= at && at < hi as i64
        })
    }

    /// The normal of a slip sheet that lies over both ends of the link into `p` along `c`, which crosses it.
    pub fn slips(&self, p: [usize; 3], c: [i32; 3]) -> Option<usize> {
        (self.slip && self.covers(p, c, 0) && self.covers(p, c, 1)).then_some(self.axis)
    }

    /// Takes the obstacles' solid cells into account: only the faces with fluid on both sides are the sheet's. Refuses a
    /// sheet that has none.
    pub fn meet(&mut self, grid: &Grid, fluid: &[bool]) -> Result<()> {
        let mut live = Vec::new();
        self.each_face(grid, self.span, |low, high| live.push([low, high].iter().all(|&c| fluid.get(c).copied().unwrap_or(false))));
        let faces = live.iter().filter(|l| **l).count();
        if faces == 0 {
            return Err(Error::Invalid(format!("baffle `{}` lies wholly in or on obstacles: no fluid on both sides of it", self.result.name)));
        }
        if faces < live.len() {
            self.result.area = faces as f64 * grid.spacing * grid.spacing;
            self.live = live;
        }
        let start = self.exchange.zip(self.result.temperature).map_or(0.0, |(e, [t, _])| (t - e.zero) / 8.0);
        if let Some(l) = &mut self.lateral {
            let [across, along] = self.span.map(|[lo, hi]| hi.saturating_sub(lo));
            let mut numbers = Vec::with_capacity(across.saturating_mul(along));
            let mut next = 0u32;
            for face in 0..across.saturating_mul(along) {
                let live = self.live.get(face).copied().unwrap_or(true);
                numbers.push(if live { next } else { NO_FACE });
                next += u32::from(live);
            }
            // A sheet as wide as a periodic box goes on across the seam.
            let round = |k: usize, n: usize| self.wrap.get(k).copied().flatten() == Some(n);
            let (round_across, round_along) = (round(0, across), round(1, along));
            let number = |i: Option<usize>, j: Option<usize>| i.zip(j).and_then(|(i, j)| numbers.get(j * across + i)).copied().unwrap_or(NO_FACE);
            let before = |i: usize, n: usize, round: bool| i.checked_sub(1).or((round && n > 1).then(|| n - 1));
            let after = |i: usize, n: usize, round: bool| if i + 1 < n { Some(i + 1) } else { (round && n > 1).then_some(0) };
            for j in 0..along {
                for i in 0..across {
                    if number(Some(i), Some(j)) != NO_FACE {
                        l.beside.push([
                            number(before(i, across, round_across), Some(j)),
                            number(after(i, across, round_across), Some(j)),
                            number(Some(i), before(j, along, round_along)),
                            number(Some(i), after(j, along, round_along)),
                        ]);
                    }
                }
            }
            // Kept as counted: no spare from the pushes above.
            l.beside.shrink_to_fit();
            let faces = l.beside.len();
            l.sheet = vec![start; faces];
            for v in [&mut l.sum, &mut l.residual, &mut l.direction, &mut l.image] {
                *v = vec![0.0; faces];
            }
        }
        if self.lateral.is_some() {
            let mut cells = Vec::with_capacity(faces);
            let mut live = self.live.iter();
            self.each_face(grid, self.span, |low, high| {
                if live.next() != Some(&false) {
                    cells.push([low as u32, high as u32]);
                }
            });
            if let Some(l) = &mut self.lateral {
                l.cells = cells;
            }
        }
        Ok(())
    }

    /// Calls `f` with the cells either side of each face of the sheet's plane over `span`, low side first.
    fn each_face(&self, grid: &Grid, span: [[usize; 2]; 2], mut f: impl FnMut(usize, usize)) {
        let [across, along] = span;
        for j in along[0]..along[1] {
            for i in across[0]..across[1] {
                let (low, high) = self.face(grid, i, j);
                f(low, high);
            }
        }
    }

    /// The cells either side of the sheet's plane in column (`i`, `j`) of its two tangential
    /// axes, low side first.
    fn face(&self, grid: &Grid, i: usize, j: usize) -> (usize, usize) {
        let mut p = [0; 3];
        p[self.axis] = self.layer - 1;
        p[(self.axis + 1) % 3] = i;
        p[(self.axis + 2) % 3] = j;
        let low = grid.index(p);
        p[self.axis] = self.layer;
        (low, grid.index(p))
    }

    /// The conductive exchange across the sheet, after the thermal streaming. The cells of `reset` (in order) are an
    /// inlet's or outlet's, set anew after this: what they get from the sheet reaches no fluid, so it is not reported.
    pub fn stream(&mut self, grid: &Grid, stride: usize, g: &[f64], next: &mut [f64], heat: &mut [f64], reset: &[u32]) -> Result<()> {
        if self.lateral.is_some() {
            return self.stream_along(stride, g, next, heat, reset);
        }
        let Some(Exchange { mix, zero, scale }) = self.exchange else { return Ok(()) };
        let q = 1 + 2 * self.axis;
        let mut tally = Tally::default();
        let mut live = self.live.iter();
        self.each_face(grid, self.span, |cell, other| {
            if live.next() == Some(&false) {
                return;
            }
            let a = g.get(q * stride + cell).copied().unwrap_or(0.0);
            let b = g.get((q + 1) * stride + other).copied().unwrap_or(0.0);
            let h = (a - b) * mix;
            if let Some(v) = next.get_mut((q + 1) * stride + cell) {
                *v = a - h;
            }
            if let Some(v) = next.get_mut(q * stride + other) {
                *v = b + h;
            }
            tally.add([cell, other], [a, b], [h, -h], reset);
        });
        tally.report(&mut self.result, zero, scale, heat.get_mut(self.group as usize..).unwrap_or_default());
        Ok(())
    }

    /// The exchange with a sheet that conducts along itself too.
    fn stream_along(&mut self, stride: usize, g: &[f64], next: &mut [f64], heat: &mut [f64], reset: &[u32]) -> Result<()> {
        let (Some(Exchange { zero, scale, .. }), Some(l)) = (self.exchange, &mut self.lateral) else { return Ok(()) };
        let q = 1 + 2 * self.axis;
        let sides = |[low, high]: [u32; 2]| [q * stride + low as usize, (q + 1) * stride + high as usize].map(|at| g.get(at).copied().unwrap_or(0.0));
        for (sum, cells) in l.sum.iter_mut().zip(&l.cells) {
            let [a, b] = sides(*cells);
            *sum = a + b;
        }
        l.solve()?;
        let mut tally = Tally::default();
        for (i, (cells, sheet)) in l.cells.iter().zip(&l.sheet).enumerate() {
            let [a, b] = sides(*cells);
            // What the two sides give is what leaves along the sheet, however far the solve got: half of what is over
            // goes back to each side, so no heat is lost.
            let given = [l.side * (a - sheet), l.side * (b - sheet)];
            let over = 0.5 * (given[0] + given[1] - l.leaving(&l.sheet, i).0);
            let [low, high] = given.map(|h| h - over);
            if let Some(v) = next.get_mut((q + 1) * stride + cells[0] as usize) {
                *v = a - low;
            }
            if let Some(v) = next.get_mut(q * stride + cells[1] as usize) {
                *v = b - high;
            }
            tally.add(cells.map(|c| c as usize), [a, b], [low, high], reset);
        }
        tally.report(&mut self.result, zero, scale, heat.get_mut(self.group as usize..).unwrap_or_default());
        Ok(())
    }

    /// The bytes it holds beside itself.
    pub fn heap_bytes(&self) -> u64 {
        let lateral = self.lateral.as_ref().map_or(0, |l| {
            size_of_val(l.cells.as_slice())
                + size_of_val(l.beside.as_slice())
                + [&l.sheet, &l.sum, &l.residual, &l.direction, &l.image].map(|v| size_of_val(v.as_slice())).iter().sum::<usize>()
        });
        (self.live.capacity() + lateral) as u64
    }
}

/// A flow's sheets for a device that steps it: where they lie, how they exchange heat, and their results from the
/// populations the device reads back.
#[derive(Debug, Clone)]
pub struct Sheets {
    baffles: Vec<Baffle>,
    grid: Grid,
    /// The temperature the device's populations are shifted by.
    shift: f64,
    /// The inlets' and outlets' cells that take new scalar populations after streaming, in order.
    reset: Vec<u32>,
}

impl Sheets {
    pub(crate) fn new(baffles: &[Baffle], grid: Grid, shift: f64, reset: &[u32]) -> Sheets {
        Sheets { baffles: baffles.to_vec(), grid, shift, reset: reset.to_vec() }
    }

    pub fn is_empty(&self) -> bool {
        self.baffles.is_empty()
    }

    /// Whether one conducts along itself.
    pub fn conduct_along(&self) -> bool {
        self.baffles.iter().any(|b| b.lateral.is_some())
    }

    /// Calls `f` with each face's normal axis and the cell on its low side.
    pub fn each_face(&self, mut f: impl FnMut(usize, usize)) {
        for b in &self.baffles {
            b.each_face(&self.grid, b.span, |low, _| f(b.axis, low));
        }
    }

    /// The share `m` of the other side's population in what a sheet of force group `group` sends back,
    /// `(1 − m) own + m other`; `None` where the group is no sheet's or there is no heat.
    pub fn mix(&self, group: usize) -> Option<f64> {
        self.baffles.iter().find(|b| (b.group as usize..b.group as usize + 2).contains(&group))?.exchange.map(|e| e.mix)
    }

    /// Each sheet's result, from the scalar populations after the last step's collision, less their share of the
    /// device's shift (`post[q cells + cell]`, empty without heat or before the first step).
    pub fn results(&self, post: &[f32]) -> Result<Vec<BaffleResult>> {
        let mut baffles = self.baffles.clone();
        if !post.is_empty() {
            let post: Vec<f64> = post.iter().map(|v| f64::from(*v) + 0.125 * self.shift).collect();
            for b in &mut baffles {
                // Nothing to stream into: the result alone.
                b.stream(&self.grid, self.grid.len(), &post, &mut [], &mut [], &self.reset)?;
            }
        }
        Ok(baffles.into_iter().map(|b| b.result).collect())
    }
}

/// The most bytes per face a sheet that conducts along itself holds.
pub(crate) const LATERAL_BYTES: u64 = (size_of::<[u32; 2]>() + size_of::<[u32; 4]>() + 5 * size_of::<f64>()) as u64;

#[cfg(test)]
mod tests {
    use super::*;

    /// A sheet over four columns whose ends are an inlet's and an outlet's cells: all four exchange heat, and what is
    /// reported is that of the two between them.
    #[test]
    fn heat_at_an_inlet_or_outlet_is_not_reported() {
        let grid = Grid { origin: [0.0; 3], spacing: 1.0, cells: [4, 2, 1] };
        let (mix, scale) = (0.25, 10.0);
        let mut sheet = Baffle {
            axis: 1,
            layer: 1,
            // The two axes after y are z and x.
            span: [[0, 1], [0, 4]],
            wrap: [None; 2],
            live: Vec::new(),
            slip: false,
            group: 0,
            exchange: Some(Exchange { mix, zero: 0.0, scale }),
            lateral: None,
            result: BaffleResult { name: "sheet".into(), area: 4.0, temperature: Some([0.0; 2]), heat_flux: Some([0.0; 2]) },
        };
        let near = |got: Option<[f64; 2]>, want: [f64; 2]| {
            assert!(got.is_some_and(|got| got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-12 * w.abs())), "{got:?} vs {want:?}");
        };
        let n = grid.len();
        // What leaves upwards (q = 3) from the low cells 0 to 3 and downwards (q = 4) from the high ones 4 to 7.
        let mut g = vec![0.0; 7 * n];
        for (i, out) in [100.0, 1.0, 2.0, 100.0].into_iter().enumerate() {
            g[3 * n + i] = out;
        }
        let run = |sheet: &mut Baffle, reset: &[u32]| {
            let (mut next, mut heat) = (vec![0.0; 7 * n], vec![0.0; 2]);
            sheet.stream(&grid, n, &g, &mut next, &mut heat, reset).unwrap();
            (next, heat)
        };
        let (all, heat) = run(&mut sheet, &[]);
        assert_eq!(heat, [203.0 * mix, -203.0 * mix]);
        near(sheet.result.heat_flux, [203.0 * mix * scale / 4.0, -203.0 * mix * scale / 4.0]);
        let (next, heat) = run(&mut sheet, &[0, 3, 4, 7]);
        assert_eq!(next, all, "every face still exchanges");
        assert_eq!(heat, [3.0 * mix, -3.0 * mix]);
        near(sheet.result.heat_flux, [3.0 * mix * scale / 2.0, -3.0 * mix * scale / 2.0]);
        near(sheet.result.temperature, [(8.0 * 3.0 - 4.0 * 3.0 * mix) / 2.0, 4.0 * 3.0 * mix / 2.0]);
        // An inlet on the low side alone: the high side keeps the heat of its four faces.
        let (_, heat) = run(&mut sheet, &[0, 1, 2, 3]);
        assert_eq!(heat, [0.0, -203.0 * mix]);
        near(sheet.result.heat_flux, [3.0 * mix * scale / 2.0, -203.0 * mix * scale / 4.0]);
    }

    /// Rounding allowed in a temperature, per unit of it and of the conduction along the sheet over that through it.
    const TOL: f64 = 1e-12;

    /// A strip of `n` faces, joined end to end or not.
    fn strip(n: usize, side: f64, along: f64, round: bool) -> Lateral {
        let n32 = n as u32;
        let beside = (0..n32)
            .map(|i| {
                let before = if i > 0 {
                    i - 1
                } else if round {
                    n32 - 1
                } else {
                    NO_FACE
                };
                let after = if i + 1 < n32 {
                    i + 1
                } else if round {
                    0
                } else {
                    NO_FACE
                };
                [before, after, NO_FACE, NO_FACE]
            })
            .collect();
        let zeros = vec![0.0; n];
        Lateral {
            side,
            along,
            cells: vec![[0; 2]; n],
            beside,
            sheet: zeros.clone(),
            sum: zeros.clone(),
            residual: zeros.clone(),
            direction: zeros.clone(),
            image: zeros,
        }
    }

    /// A wave is an eigenvector of the five-point conduction: with sides that vary as cos(φ i) the sheet does too, by
    /// B / (2B + 2 · 8K (1 − cos φ)) of their sum; an even part goes through as if there were no conduction along it.
    /// With free ends the wave cos(φ (i + ½)), φ = π m / n, is one.
    #[test]
    fn the_sheet_smooths_a_wave_as_the_five_point_conduction_does() {
        let n = 48;
        for along in [0.001, 1.0, 10_000.0] {
            for round in [true, false] {
                let phase = if round { std::f64::consts::TAU * 3.0 } else { std::f64::consts::PI * 3.0 } / n as f64;
                let wave = |i: usize| (phase * (i as f64 + 0.5)).cos();
                let mut l = strip(n, 0.7, along, round);
                l.sum = (0..n).map(|i| 0.5 + wave(i)).collect();
                l.solve().unwrap();
                let share = 0.7 / (1.4 + 2.0 * along * (1.0 - phase.cos()));
                for (i, got) in l.sheet.iter().enumerate() {
                    let exact = 0.25 + share * wave(i);
                    assert!((got - exact).abs() < TOL * (1.0 + along), "{along}, {round}, face {i}: {got} vs {exact}");
                }
            }
        }
    }

    /// A sheet that conducts along itself far better than through itself still takes the mean of its sides: heat on one of two
    /// faces, S = ¼ of it on both.
    #[test]
    fn a_very_conductive_sheet_takes_the_mean_of_its_sides() {
        for along in [1e8, 1e12, 1e15] {
            let mut l = strip(2, 1.0, along, false);
            l.sum = vec![1.0, 0.0];
            l.solve().unwrap();
            assert!(l.sheet.iter().all(|s| (s - 0.25).abs() < 0.25 / along + TOL), "{along}: {:?}", l.sheet);
        }
    }

    #[test]
    fn a_balance_that_is_not_finite_is_an_error() {
        let mut l = strip(8, 0.7, 1.0, false);
        l.sum = vec![f64::NAN; 8];
        assert!(l.solve().is_err());
    }
}
